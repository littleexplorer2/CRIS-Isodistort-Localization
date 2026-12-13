"""Synthetic filesystem regressions. Real browser evidence is kept separately."""

from argparse import Namespace
from datetime import datetime, timedelta, timezone
from http.client import RemoteDisconnected
import json
import os
from pathlib import Path
import shutil
from socket import gaierror
from ssl import SSLCertVerificationError, SSLEOFError
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from urllib.parse import quote

import requests
from urllib3.exceptions import MaxRetryError, NameResolutionError, ProtocolError, ReadTimeoutError
from urllib3.exceptions import SSLError as Urllib3SSLError

from capture import (
    ARCHIVE, DISTORTION_PAGE, HISTORICAL_ARCHIVE, HTTP_EXPORT_OPTIONS, METHOD4_BASIS,
    MODE_EXPORT_PREFIX_WIDTH, Page, RESULT_FILES, archive, batch_lock, browser_download_is_new, check_method3_context,
    check_mode_labels, check_transfer_receipt, digest,
    match_displacive_export_labels, receive, start, write_json,
)
from capture_http import OFFICIAL, OfficialResponseError, Website, connection_retry_reason
from edge_batch import DOWNLOADS, EdgeBatch


CELL = "\n".join(f"_cell_{key} {value}" for key, value in zip(
    ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"),
    ("4.5", "4.5", "10.1", "90", "90", "90"), strict=True,
))
LATTICE = "a=4.50000, b=4.50000, c=10.10000, alpha=90.00000, beta=90.00000, gamma=90.00000"
IDENTITY = "139 I4/mmm, basis={(1,0,0),(0,1,0),(0,0,1)}, origin=(0,0,0), s=1, i=1"
ROW = f"GM1+ P1 (a) {IDENTITY}"


class ArchiveTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name).resolve()
        self.parent = self.root / "New material.cif"
        self.parent.write_text("data_example\n" + CELL, encoding="utf-8")

    def test_http_connect_timeout_is_recorded_then_retried_at_lower_frequency(self):
        site = Website(request_interval=15)
        self.addCleanup(site.close)
        output = self.root / "website.html"
        reply = SimpleNamespace(url=OFFICIAL, status_code=200, headers={}, content=b"real reply fixture")
        with patch("capture_http.sleep") as pause, patch.object(
            site.session, "request", side_effect=[requests.ConnectTimeout("fixture timeout"), reply],
        ) as request, patch("builtins.print"):
            saved = site.request("GET", OFFICIAL, output)
        self.assertEqual(request.call_count, 2)
        self.assertEqual(request.call_args_list[0], request.call_args_list[1])
        self.assertEqual(pause.call_args_list[-1].args, (45,))
        diagnostic = json.loads(output.with_name("website.html.connect-timeout-1.json").read_text(encoding="utf-8"))
        self.assertEqual(diagnostic["url"], OFFICIAL)
        self.assertNotIn("status", diagnostic)
        self.assertEqual(saved.record["status"], 200)
        self.assertEqual(output.read_bytes(), reply.content)

    def test_http_denial_is_saved_without_connection_retry(self):
        site = Website(request_interval=15)
        self.addCleanup(site.close)
        output = self.root / "denied.html"
        denied = SimpleNamespace(url=OFFICIAL, status_code=403, headers={}, content=b"403 fixture")
        with patch("capture_http.sleep"), patch.object(site.session, "request", return_value=denied) as request:
            with self.assertRaises(OfficialResponseError) as error:
                site.request("GET", OFFICIAL, output)
        self.assertEqual(error.exception.status, 403)
        request.assert_called_once()
        self.assertEqual(output.read_bytes(), denied.content)

    def test_http_dns_failures_preserve_diagnostics_and_stop_after_retries(self):
        site = Website(request_interval=15)
        self.addCleanup(site.close)
        output = self.root / "dns-failed.html"
        cause = NameResolutionError("landau3.byu.edu", None, gaierror(11001, "fixture DNS failure"))
        error = requests.ConnectionError(MaxRetryError(None, OFFICIAL, cause))
        with patch("capture_http.sleep") as pause, patch.object(
            site.session, "request", side_effect=error,
        ) as request, patch("builtins.print"):
            with self.assertRaises(requests.ConnectionError):
                site.request("GET", OFFICIAL, output)
        self.assertEqual(request.call_count, 3)
        self.assertEqual([call.args[0] for call in pause.call_args_list], [0, 45, 90])
        self.assertEqual(len(list(self.root.glob("dns-failed.html.dns-resolution-*.json"))), 3)
        self.assertFalse(output.exists())

    def test_http_tls_eof_is_retryable_while_certificate_verification_is_enforced(self):
        def connection_error(cause):
            return requests.exceptions.SSLError(MaxRetryError(None, OFFICIAL, Urllib3SSLError(cause)))

        self.assertEqual(connection_retry_reason(connection_error(SSLEOFError(8, "fixture EOF"))), "tls-eof")
        self.assertIsNone(connection_retry_reason(connection_error(SSLCertVerificationError("fixture cert"))))

    def test_http_remote_disconnect_records_failed_attempts_and_preserves_the_response(self):
        site = Website(request_interval=15)
        self.addCleanup(site.close)
        output = self.root / "resumed.html"
        closed = requests.ConnectionError(ProtocolError(
            "Connection aborted.", RemoteDisconnected("Remote end closed connection without response"),
        ))
        reply = SimpleNamespace(url=OFFICIAL, status_code=200, headers={}, content=b"fresh reply")
        with patch("capture_http.sleep") as pause, patch.object(
            site.session, "request", side_effect=[closed, closed, reply],
        ) as request, patch("builtins.print"):
            saved = site.request("POST", OFFICIAL, output, fields=[("input", "displaydistort")])
        self.assertEqual(request.call_count, 3)
        self.assertEqual([call.args[0] for call in pause.call_args_list], [0, 45, 90])
        self.assertTrue(all(call == request.call_args_list[0] for call in request.call_args_list))
        self.assertEqual(len(list(self.root.glob("resumed.html.remote-disconnected-*.json"))), 2)
        self.assertEqual(saved.record["status"], 200)
        self.assertEqual(output.read_bytes(), reply.content)

    def test_http_handshake_timeout_is_retried_but_response_read_timeout_is_not(self):
        site = Website(request_interval=15)
        self.addCleanup(site.close)
        output = self.root / "handshake.html"
        handshake = ReadTimeoutError(None, OFFICIAL, "read timeout=15")
        handshake.__cause__ = TimeoutError("_ssl.c:983: The handshake operation timed out")
        reply = SimpleNamespace(url=OFFICIAL, status_code=200, headers={}, content=b"fresh reply")
        with patch("capture_http.sleep") as pause, patch.object(
            site.session, "request", side_effect=[requests.ReadTimeout(handshake), reply],
        ) as request, patch("builtins.print"):
            saved = site.request("GET", OFFICIAL, output)
        self.assertEqual(request.call_count, 2)
        self.assertEqual(pause.call_args_list[-1].args, (45,))
        self.assertTrue(output.with_name("handshake.html.tls-handshake-timeout-1.json").is_file())
        self.assertEqual(saved.record["status"], 200)
        response_read = ReadTimeoutError(None, OFFICIAL, "read timeout=100")
        response_read.__cause__ = TimeoutError("The read operation timed out")
        self.assertIsNone(connection_retry_reason(requests.ReadTimeout(response_read)))

    def test_fixed_width_mode_field_requires_unique_literal_details_match(self):
        prefix = "I4/mmm[1/6,1/3,1/2]GP1(" + "a,-0.577a;" * 14 + "a,0.577a)"
        site = "[Al1:d:dsp]A1(a)"
        printed = prefix[:MODE_EXPORT_PREFIX_WIDTH] + site
        complete = prefix + site
        self.assertEqual(match_displacive_export_labels([printed], [complete]), [complete])
        for damaged in (prefix[:MODE_EXPORT_PREFIX_WIDTH - 1] + site, printed.replace("GP1", "GP2")):
            with self.assertRaisesRegex(ValueError, "No unique"):
                match_displacive_export_labels([damaged], [complete])
        alternative = prefix[:-8] + "0.1234a)" + site
        with self.assertRaisesRegex(ValueError, "No unique"):
            match_displacive_export_labels([printed, printed], [complete, alternative])

    def test_fixed_width_exports_preserve_internal_spacing(self):
        k_point = "[1/6,1/3,1/2]"
        prefix = f"I4/mmm{k_point}GP1(" + "a,-0.577a;" * 14 + "a,0.577a)"
        printed_prefix = prefix[:MODE_EXPORT_PREFIX_WIDTH]
        site = "[Al1:d:dsp]"
        mode = "A1(a)"
        cif = f"_iso_displacivemode_number 1\n1 {printed_prefix}{site}{mode} 0.0\n"
        topas = f"prm !a1 0.0 '{printed_prefix}{site} {mode}\n"
        isoviz = f"!irreplist\n1 GP1\n!displacivemodelist\n1 1 0.0 1.0 1 {k_point}GP1{site}{mode}\n"
        html = self.root / "details.html"
        html.write_text(f"<pre>\n{prefix}{site}{mode} normfactor = 1.0\n</pre>", encoding="utf-8")
        details = Page(html)
        check_mode_labels(cif, isoviz, topas, details, "GP1")
        for cif_input, topas_input in (
            (cif.replace("-0.577a", "-0.5 77a", 1), topas),
            (cif.replace("-0.577a", "-0.5 77a", 1), topas.replace("-0.577a", "-0.5 77a", 1)),
        ):
            with self.assertRaisesRegex(ValueError, "No unique"):
                check_mode_labels(cif_input, isoviz, topas_input, details, "GP1")

    def test_isoviz_requires_k_for_ambiguous_short_labels(self):
        first_k, second_k = "[1/3,0,0]", "[2/3,0,0]"
        short_label = "SM1[Eu1:a:dsp]Eu(a)"
        full = [f"I4/mmm{k}SM1(a)[Eu1:a:dsp]Eu(a)" for k in (first_k, second_k)]
        cif = f"_iso_displacivemode_number 2\n1 {full[0]} 0.0\n2 {full[1]} 0.0\n"
        topas = f"prm !a1 0.0 '{full[0]}\nprm !a2 0.0 '{full[1]}\n"
        isoviz = (f"!irreplist\n1 SM1\n2 SM1\n!displacivemodelist\n"
                  f"1 1 0.0 1.0 1 {first_k}{short_label}\n1 2 0.0 1.0 2 {second_k}{short_label}\n")
        html = self.root / "details.html"
        html.write_text(f"<pre>\n{full[0]} normfactor = 1\n{full[1]} normfactor = 1\n</pre>", encoding="utf-8")
        details = Page(html)
        check_mode_labels(cif, isoviz, topas, details, "SM1")
        with self.assertRaisesRegex(ValueError, "disagree"):
            check_mode_labels(cif, isoviz.replace(first_k, ""), topas, details, "SM1")

    def test_browser_file_intake_excludes_an_older_file_modified_after_the_click(self):
        action = datetime.now(timezone.utc) - timedelta(seconds=5)
        modified = action.timestamp() + 1
        older = SimpleNamespace(st_mtime=modified, st_birthtime=action.timestamp() - 60)
        new_file = SimpleNamespace(st_mtime=modified, st_birthtime=modified)
        self.assertFalse(browser_download_is_new(older, action, has_download_event=False))
        self.assertTrue(browser_download_is_new(new_file, action, has_download_event=False))

    def prepare(self, track, session=None, *, details_footer=True):
        run = Path(start(Namespace(parent=self.parent, daughter=None, method=1,
                                   track=track, query=None, run_id=track, session=session), self.root)["run"])
        downloads = run / "downloads"
        listing = downloads / "candidates.html"
        listing.write_text(
            '<!-- saved from url=(0043)https://landau3.byu.edu/isodistortform.php -->\n'
            '<title>ISODISTORT: order parameter direction</title>'
            '<input name="origintype" value="method1">'
            f'<input name="lattparam" value="{LATTICE}">'
            f'<input name="orderparam" type="radio" value="selected">{ROW}<br>',
            encoding="utf-8",
        )
        contents = {
            "cif": f"# This file was generated by ISODISTORT\n# Lattice parameters: {LATTICE}\n"
                   f"# IR: GM1+, test\n# P1 (a) {IDENTITY}\ndata_example\n{CELL}\n"
                   "_iso_parent-to-child.transform_Pp_abc a,b,c;0,0,0\n"
                   "_iso_displacivemode_number 0\n_iso_strainmode_number 0\n",
            "isoviz": "!isoversion 6.12\n!child_space_group_number\n139\n"
                      "!parentorigin\n0.00000 0.00000 0.00000\n"
                      "!parentbasis\n1.00000 0.00000 0.00000\n0.00000 1.00000 0.00000\n"
                      "0.00000 0.00000 1.00000\n!irreplist\n1 GM1+\n",
            "topas": "'Topas .str file generated by ISODISTORT\nspace_group 139\n"
                     " a 4.5\n b 4.5\n c 10.1\n al 90\n be 90\n ga 90\n",
            "details": '<!-- saved from url=(0043)https://landau3.byu.edu/isodistortform.php -->\n'
                       f"<title>ISODISTORT: complete modes details</title><pre>{IDENTITY}\n</pre>",
        }
        files = {kind: downloads / name for kind, name in RESULT_FILES.items()}
        resource_dir = files["details"].with_name(files["details"].stem + "_files")
        resource_dir.mkdir()
        (resource_dir / "docs.css").write_text("/* synthetic */", encoding="utf-8")
        contents["details"] += f'<link rel="stylesheet" href="./{resource_dir.name}/docs.css">'
        if track == "official" and details_footer:
            for name in ("swingjs2.js.download", "isodistort.js.download"):
                (resource_dir / name).write_text("/* synthetic */", encoding="utf-8")
                contents["details"] += f'\n<script src="./{resource_dir.name}/{name}"></script>'
        for role, path in files.items():
            path.write_text(contents[role], encoding="utf-8")
        receipt = run / "receipt.json"
        write_json(receipt, {
            "source_url": "https://landau3.byu.edu/isodistortform.php",
            "uploaded_parent": self.parent.name, "candidate_row": ROW,
            "result_page": listing.relative_to(run).as_posix(),
            "files": {role: path.relative_to(run).as_posix() for role, path in files.items()},
        })
        return run, receipt, files, resource_dir

    def test_new_crystal_experiment_and_idempotent_receipt_recovery(self):
        run, receipt, files, _ = self.prepare("experiment")
        result = archive(run, receipt, self.root)
        destination = Path(result["destination"])
        self.assertIn("verified", destination.parts)
        self.assertFalse((self.root / ARCHIVE).exists())
        self.assertEqual(digest(destination / "subgroup.cif"), digest(files["cif"]))
        receipt.with_name("receipt.json.verified.json").unlink()
        self.assertEqual(archive(run, receipt, self.root)["sha256"], result["sha256"])
        self.assertTrue(receipt.with_name("receipt.json.verified.json").is_file())

    def prepare_edge_batch(self, track="experiment"):
        run, _, files, resources = self.prepare(track, session="batch")
        listing = run / "downloads/candidates.html"
        page = Page(listing)
        write_json(run / "候选索引.json", {"source": "downloads/candidates.html", "sha256": digest(listing),
                   "url": page.source_url, "count": 1, "candidates": [{"row_number": 1, "row": ROW}]})
        inbox = self.root / "Downloads"
        inbox.mkdir()
        after = (datetime.now(timezone.utc) - timedelta(seconds=1)).isoformat()
        for role in DOWNLOADS:
            (inbox / files[role].name).write_bytes(files[role].read_bytes())
        args = Namespace(run=run, first=1, last=1, inbox=inbox, checkpoint=None)
        return args, files, resources, after

    def test_manual_save_to_candidate_needs_no_shared_inbox(self):
        args, files, _, after = self.prepare_edge_batch()
        args.inbox = None
        batch = EdgeBatch(args, self.root)
        self.assertEqual(batch.inbox, batch.slot)
        target = batch.slot / RESULT_FILES["cif"]
        target.write_bytes(files["cif"].read_bytes())
        ident = target.stat().st_ino
        batch.receive_download({"role": "cif", "name": target.name, "after": after}, {"edge_id": 10})
        self.assertEqual(target.stat().st_ino, ident)
        self.assertEqual(batch.received_roles(), {"cif"})

    def test_edge_batch_halts_same_row_and_reuses_successful_intake(self):
        args, files, resources, after = self.prepare_edge_batch()
        batch = EdgeBatch(args, self.root)
        for edge_id, role in enumerate(DOWNLOADS, start=110):
            event = {"kind": "download", "role": role, "name": RESULT_FILES[role], "edge_id": edge_id, "after": after}
            with self.assertRaisesRegex(ValueError, "当前候选"):
                batch.confirm({**event, "candidate": 2})
            self.assertTrue((args.inbox / RESULT_FILES[role]).is_file())
            batch.confirm({**event, "candidate": 1})
        batch = EdgeBatch(args, self.root)
        self.assertEqual(batch.received_roles(), set(DOWNLOADS))
        details = {"kind": "details", "candidate": 1, "row": ROW, "edge_id": 115}
        with self.assertRaisesRegex(ValueError, "existing nonempty"):
            batch.confirm(details)
        self.assertEqual(batch.number, 1)
        self.assertFalse(batch.receipt.is_file())
        shutil.copy2(files["details"], batch.slot)
        with self.assertRaises(ValueError):
            batch.confirm(details)
        self.assertTrue(batch.receipt.is_file())
        with self.assertRaisesRegex(ValueError, "已登记的详情网页 Edge 条目 ID"):
            batch.confirm({**details, "edge_id": 9999})
        shutil.copytree(resources, batch.slot / resources.name)
        with patch.object(batch, "log", side_effect=OSError("interrupted telemetry")):
            with self.assertRaisesRegex(OSError, "interrupted telemetry"):
                batch.confirm(details)
        self.assertEqual(json.loads(batch.receipt.read_text(encoding="utf-8"))["details_edge_id"], 115)
        self.assertTrue(EdgeBatch(args, self.root).done)
        self.assertFalse((self.root / ARCHIVE).exists())

    def test_edge_batch_receives_and_archives_a_formal_run(self):
        args, files, resources, after = self.prepare_edge_batch("official")
        batch = EdgeBatch(args, self.root)
        for edge_id, role in enumerate(DOWNLOADS, start=110):
            batch.confirm({"kind": "download", "candidate": 1, "role": role,
                           "name": RESULT_FILES[role], "edge_id": edge_id, "after": after})
        batch = EdgeBatch(args, self.root)
        self.assertEqual(batch.received_roles(), set(DOWNLOADS))
        shutil.copy2(files["details"], batch.slot)
        shutil.copytree(resources, batch.slot / resources.name)
        receipt = batch.receipt
        confirmation = {"kind": "details", "candidate": 1, "row": ROW, "edge_id": 115}
        details = batch.slot / files["details"].name
        complete = details.read_text(encoding="utf-8")
        incomplete, start_script, scripts = complete.partition("\n<script ")
        remote = complete.replace(f"./{resources.name}/swingjs2.js.download", "https://landau3.byu.edu/swingjs2.js")
        for page in (incomplete, start_script + scripts + incomplete, remote):
            details.write_text(page, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "缺少官网输出结束部分"):
                batch.confirm(confirmation)
            self.assertEqual(batch.number, 1)
            self.assertFalse(receipt.exists())
        details.write_text(complete, encoding="utf-8")
        batch.confirm(confirmation)
        verified = json.loads(receipt.with_suffix(".json.verified.json").read_text(encoding="utf-8"))
        destination = self.root / ARCHIVE / self.parent.name / "官网" / "Method1" / "GM1+_P1_SG139"
        self.assertEqual(Path(verified["destination"]), destination)
        self.assertEqual(verified["sha256"]["subgroup.cif"], digest(destination / "subgroup.cif"))
        self.assertTrue(EdgeBatch(args, self.root).done)

    def test_edge_batch_records_actual_browser_files_without_history_ids(self):
        args, files, resources, after = self.prepare_edge_batch("official")
        browser = {"tab_id": 1200, "source_url": "https://landau3.byu.edu/isodistortform.php"}
        cif = {"kind": "download", "candidate": 1, "role": "cif", "after": after, "browser": browser}
        with self.assertRaisesRegex(ValueError, "条目 ID"):
            EdgeBatch(args, self.root).confirm(cif)
        args.browser_file_receipts = True
        batch = EdgeBatch(args, self.root)
        with self.assertRaisesRegex(ValueError, "实际官网操作和保存文件证据"):
            batch.confirm({"kind": "download", "candidate": 1, "role": "cif", "name": "subgroup.cif",
                           "after": after, "edge_id": 1234})
        wrong_path = {**browser, "download_event_path": str(self.root / "subgroup.cif")}
        with self.assertRaisesRegex(ValueError, "已登记的下载目录"):
            batch.confirm({**cif, "browser": wrong_path})
        stale = (datetime.now(timezone.utc) + timedelta(minutes=1)).isoformat()
        with self.assertRaisesRegex(ValueError, "不晚于本次确认"):
            batch.confirm({**cif, "after": stale})
        inbox_cif = args.inbox / "subgroup.cif"
        future_mtime = (datetime.now(timezone.utc) + timedelta(minutes=1)).timestamp()
        os.utime(inbox_cif, (future_mtime, future_mtime))
        with self.assertRaisesRegex(ValueError, "尚未出现唯一完成"):
            batch.confirm(cif)
        inbox_cif.write_bytes(files["cif"].read_bytes())
        second_cif = args.inbox / "subgroup (1).cif"
        second_cif.write_bytes(files["cif"].read_bytes())
        saved_at = datetime.now(timezone.utc).timestamp()
        os.utime(inbox_cif, (saved_at, saved_at))
        os.utime(second_cif, (saved_at, saved_at))
        for confirmation in (cif, {**cif, "name": "subgroup.cif"}, {**cif, "browser": {
            **browser, "download_event_path": str(args.inbox / "subgroup.cif"),
        }}):
            with self.assertRaisesRegex(ValueError, "尚未出现唯一完成"):
                batch.confirm(confirmation)
        second_cif.unlink()
        batch.confirm(cif)
        for role in ("isoviz", "topas"):
            event = {**browser, "download_event_path": str(args.inbox / RESULT_FILES[role])}
            batch.confirm({**cif, "role": role, "browser": event})
        details = batch.slot / RESULT_FILES["details"]
        details.write_bytes(files["details"].read_bytes())
        shutil.copytree(resources, batch.slot / resources.name)
        evidence = {"kind": "details", "candidate": 1, "row": ROW, "after": after, "browser": browser}
        earlier_mtime = datetime.fromisoformat(after).timestamp() - 2
        os.utime(details, (earlier_mtime, earlier_mtime))
        with self.assertRaisesRegex(ValueError, "早于本次另存"):
            batch.confirm(evidence)
        details.write_bytes(files["details"].read_bytes())
        receipt = batch.receipt
        batch.confirm(evidence)
        details_receipt = json.loads(receipt.read_text(encoding="utf-8"))
        self.assertEqual(details_receipt["details_browser_file"], {**browser, "after": after})
        self.assertNotIn("details_edge_id", details_receipt)
        cif_receipt = args.run / "download_receipts/c001-attempt-01/subgroup.cif.json"
        self.assertEqual(json.loads(cif_receipt.read_text(encoding="utf-8"))["browser_file"],
                         {**browser, "after": after})
        verified = json.loads(receipt.with_suffix(".json.verified.json").read_text(encoding="utf-8"))
        self.assertEqual(verified["transfer_receipts_sha256"][cif_receipt.relative_to(args.run).as_posix()],
                         digest(cif_receipt))
        original = cif_receipt.read_bytes()
        changed = json.loads(original)
        changed["browser_file"]["tab_id"] = 1201
        cif_receipt.write_text(json.dumps(changed), encoding="utf-8")
        with self.assertRaisesRegex(FileExistsError, "already used for another set"):
            archive(args.run, receipt, self.root)
        cif_receipt.unlink()
        with self.assertRaisesRegex(ValueError, "needs its browser transfer receipt"):
            archive(args.run, receipt, self.root)
        cif_receipt.write_bytes(original)
        self.assertTrue(EdgeBatch(args, self.root).done)

    def test_edge_batch_accepts_a_completed_edge_entry_with_a_retained_creation_time(self):
        args, files, _, _ = self.prepare_edge_batch("official")
        args.browser_file_receipts = True
        batch = EdgeBatch(args, self.root)
        source = args.inbox / "subgroup.cif"
        created = datetime.fromtimestamp(source.stat().st_birthtime, timezone.utc)
        modified = datetime.now(timezone.utc)
        submitted = created + (modified - created) / 2
        self.assertLess(created, submitted)
        os.utime(source, (modified.timestamp(), modified.timestamp()))
        browser = {"tab_id": 1200, "source_url": "https://landau3.byu.edu/isodistortform.php"}
        confirmation = {"kind": "download", "candidate": 1, "role": "cif", "after": submitted.isoformat(),
                        "browser": browser, "name": source.name}
        with self.assertRaisesRegex(ValueError, "尚未出现唯一完成"):
            batch.confirm(confirmation)
        with self.assertRaisesRegex(ValueError, "已完成的 Edge 下载条目"):
            batch.confirm({**confirmation, "edge_id": 1234})
        visible = {**browser, "download_completed": True}
        batch.confirm({**confirmation, "browser": visible, "edge_id": 1234})
        captured = batch.slot / "subgroup.cif"
        note = check_transfer_receipt(args.run, captured, digest(files["cif"]), "official")
        transfer = json.loads(note.read_text(encoding="utf-8"))
        self.assertEqual(transfer["edge_id"], 1234)
        self.assertEqual(transfer["visible_edge_download"], {**visible, "after": submitted.isoformat()})
        self.assertNotIn("file_created_at", transfer)

    def prepare_http_receipt(self, order="selected", maximal=False, *, details_footer=True):
        with self.parent.open("a", encoding="utf-8") as source:
            source.write("\nloop_\n_atom_site_label\n_atom_site_type_symbol\nAl1 Al\n")
        run, receipt, files, resources = self.prepare("official", details_footer=details_footer)
        site = "https://landau3.byu.edu"
        endpoint = f"{site}/isodistortform.php"
        upload_endpoint = f"{site}/isodistortuploadfile.php"

        def form(operation, action=endpoint):
            return (f'<form method="POST" action="{action}">'
                    f'<input name="input" value="{operation}"></form>')

        def response(path, url, method, fields=None, previous=None, upload=None):
            record = {"url": url, "method": method, "status": 200, "bytes": path.stat().st_size,
                      "sha256": digest(path)}
            if previous is not None:
                record.update(form_source_sha256=previous["sha256"], fields=fields)
            if upload is not None:
                record["upload"] = upload
            sidecar = path.with_name(path.name + ".http.json")
            write_json(sidecar, record)
            return {**record, "path": path.relative_to(run).as_posix(), "record_sha256": digest(sidecar)}

        def raw(name, data):
            path = run / "downloads" / name
            path.write_text(data, encoding="utf-8")
            return path

        parent_hash = digest(self.parent)
        home = response(raw("home.html", form("uploadparentcif", upload_endpoint)), f"{site}/isodistort.php", "GET")
        uploaded = response(raw("upload.html", form("uploadparentcif")), upload_endpoint, "POST",
                            [["input", "uploadparentcif"]], home,
                            {"name": self.parent.name, "sha256": parent_hash})
        search = response(raw("search.html", form("isosubgroup") +
                              '<input name="wyatom001" value="Al1"><input name="wyatomtype001" value="Al">'),
                          endpoint, "POST",
                          [["input", "uploadparentcif"]], uploaded)
        listing_path = run / "downloads/candidates.html"
        listing_path.write_text(
            listing_path.read_text(encoding="utf-8").split("\n", 1)[1]
            + form("distort"), encoding="utf-8",
        )
        filters = [["isosubgroup", "no choice"], ["isolattice", "no choice"], ["isoplattice", "no choice"]]
        if maximal:
            filters.append(["maximal", "yes"])
        listing = response(listing_path, endpoint, "POST", [["input", "isosubgroup"], *filters], search)
        distortion = response(raw("distortion.html", form("displaydistort") + f"<pre>{IDENTITY}</pre>"),
                              endpoint, "POST", [["input", "distort"], ["orderparam", order]], listing)
        details = files["details"]
        text = details.read_text(encoding="utf-8").split("\n", 1)[1].replace(".js.download", ".js")
        for script in resources.glob("*.js.download"):
            script.rename(script.with_suffix(""))
        details.write_text(text, encoding="utf-8")
        assets = {}
        raw_markup = text
        for asset in resources.iterdir():
            relative = f"{resources.name}/{asset.name}"
            reference = f"/swingjs/{asset.name}" if asset.name == "swingjs2.js" else f"/{asset.name}"
            raw_markup = raw_markup.replace(f"./{relative}", reference)
            assets[relative] = {"url": f"{site}{reference}", "method": "GET", "status": 200,
                                "sha256": digest(asset), "bytes": asset.stat().st_size, "references": [reference]}
        details_raw = raw("details.raw.html", raw_markup)
        replies = {role: response(details_raw if role == "details" else files[role], endpoint, "POST",
                                  [["input", "displaydistort"], ["origintype", operation]], distortion)
                   for role, operation in HTTP_EXPORT_OPTIONS.items()}
        proof = run / "http-evidence.json"
        write_json(proof, {
            "schema": 2, "parent_sha256": parent_hash, "form_sources": [home, uploaded, search],
            "responses": {"listing": listing, "distortion": distortion, **replies},
            "details_assets": assets,
        })
        recorded = json.loads(receipt.read_text(encoding="utf-8"))
        receipt.unlink()
        write_json(receipt, {**recorded, "official_http": proof.name})
        return run, receipt, details

    def test_official_http_response_chain_and_mode_details_are_verified(self):
        run, receipt, details = self.prepare_http_receipt()
        result = archive(run, receipt, self.root)
        self.assertIn("official_http", result)
        details.write_text(details.read_text(encoding="utf-8").replace("s=1, i=1", "s=1,\ni=1"), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "offline modes page differs"):
            archive(run, receipt, self.root)

    def test_official_http_capture_rejects_an_unselected_order_parameter(self):
        run, receipt, _ = self.prepare_http_receipt(order="another-candidate")
        with self.assertRaisesRegex(ValueError, "does not match the selected candidate"):
            archive(run, receipt, self.root)
        self.assertFalse((self.root / ARCHIVE).exists())

    def test_official_http_capture_rejects_details_without_a_local_footer(self):
        run, receipt, _ = self.prepare_http_receipt(details_footer=False)
        with self.assertRaisesRegex(ValueError, "缺少官网输出结束部分"):
            archive(run, receipt, self.root)
        self.assertFalse((self.root / ARCHIVE).exists())

    def test_official_http_capture_rejects_a_filtered_method1_listing(self):
        run, receipt, _ = self.prepare_http_receipt(maximal=True)
        with self.assertRaisesRegex(ValueError, "registered unrestricted search"):
            archive(run, receipt, self.root)
        self.assertFalse((self.root / ARCHIVE).exists())

    def test_edge_batch_paused_topas_requires_original_time_and_fingerprint(self):
        args, _, _, after = self.prepare_edge_batch()
        source = args.inbox / "topas.str"
        expected_hash = digest(source)
        index = json.loads((args.run / "候选索引.json").read_text(encoding="utf-8"))
        args.checkpoint = "paused.json"
        write_json(args.run.parent / args.checkpoint, {
            "state": "paused", "method1": {"list_sha256": index["sha256"], "listed_candidates": 1,
                "resume": {"row_number": 1, "row": ROW, "slot": "experiment/downloads/c001-attempt-01",
                    "pending_topas": {"source_path": str(source), "name": "topas.str",
                                      "pre_click_utc": after, "sha256": expected_hash}}},
        })
        batch = EdgeBatch(args, self.root)
        event = {"kind": "download", "candidate": 1, "role": "topas", "name": "topas.str",
                 "edge_id": 120, "after": after}
        with self.assertRaisesRegex(ValueError, "原提交时间"):
            batch.confirm({**event, "after": (datetime.fromisoformat(after) - timedelta(seconds=1)).isoformat()})
        content = source.read_bytes()
        source.write_bytes(content + b"extra")
        with self.assertRaisesRegex(ValueError, "different|differs"):
            batch.confirm(event)
        self.assertTrue(source.is_file())
        self.assertFalse((batch.slot / source.name).exists())
        source.write_bytes(content)
        with patch.object(batch, "log", side_effect=OSError("interrupted telemetry")):
            with self.assertRaisesRegex(OSError, "interrupted telemetry"):
                batch.confirm(event)
        self.assertEqual(digest(batch.slot / source.name), expected_hash)
        self.assertEqual(EdgeBatch(args, self.root).received_roles(), {"topas"})
        transfer_path = args.run / "download_receipts" / batch.slot.name / "topas.str.json"
        transfer = json.loads(transfer_path.read_text(encoding="utf-8"))
        self.assertEqual(transfer["edge_id"], 120)
        transfer["after"] = (datetime.fromisoformat(after) - timedelta(seconds=1)).isoformat()
        transfer_path.write_text(json.dumps(transfer), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "与暂停断点中的原下载不符"):
            EdgeBatch(args, self.root).received_roles()

    def test_edge_batch_uses_one_lock_per_run(self):
        args, _, _, _ = self.prepare_edge_batch()
        with batch_lock(args.run):
            with self.assertRaisesRegex(ValueError, "已有一个收件批次"), batch_lock(args.run):
                self.fail("two batches hold the same run lock")
        with batch_lock(args.run):
            self.assertTrue((args.run / ".edge-batch.lock").is_file())

    def test_edge_batch_does_not_resume_through_receipt_for_other_slot(self):
        args, files, resources, after = self.prepare_edge_batch()
        batch = EdgeBatch(args, self.root)
        for edge_id, role in enumerate(DOWNLOADS, start=121):
            batch.confirm({"kind": "download", "candidate": 1, "role": role,
                           "name": RESULT_FILES[role], "edge_id": edge_id, "after": after})
        old = batch.slot.with_name("c001-attempt-02")
        old.mkdir()
        for path in files.values():
            shutil.copy2(path, old)
        shutil.copytree(resources, old / resources.name)
        receipt = batch.expected_receipt()
        receipt["files"] = {role: (old / filename).relative_to(args.run).as_posix()
                            for role, filename in RESULT_FILES.items()}
        write_json(batch.receipt, receipt)
        archive(args.run, batch.receipt, self.root)
        with self.assertRaisesRegex(ValueError, "实验槽不一致"):
            EdgeBatch(args, self.root)

    def test_official_destination_preserves_existing_bytes(self):
        run, receipt, _, _ = self.prepare("official")
        destination = self.root / ARCHIVE / self.parent.name / "官网/Method1/GM1+_P1_SG139"
        destination.mkdir(parents=True)
        existing = destination / "subgroup.cif"
        existing.write_text("existing", encoding="utf-8")
        with self.assertRaises(FileExistsError):
            archive(run, receipt, self.root)
        self.assertEqual(existing.read_text(encoding="utf-8"), "existing")
        self.assertEqual(list(destination.iterdir()), [existing])

    def test_wrong_isoviz_group_is_rejected(self):
        run, receipt, files, _ = self.prepare("official")
        original = files["isoviz"].read_text(encoding="utf-8")
        files["isoviz"].write_text(original.replace("139", "71"), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "subgroup differs"):
            archive(run, receipt, self.root)
        self.assertFalse((self.root / ARCHIVE).exists())

    def test_missing_resource_prevents_publication(self):
        run, receipt, _, resources = self.prepare("official")
        (resources / "docs.css").unlink()
        with self.assertRaisesRegex(ValueError, "nonempty regular file"):
            archive(run, receipt, self.root)
        self.assertFalse((self.root / ARCHIVE).exists())

    def test_official_archive_rejects_details_without_a_local_footer(self):
        run, receipt, files, resources = self.prepare("official")
        complete = files["details"].read_text(encoding="utf-8")
        incomplete = complete.partition("\n<script ")[0]
        remote = complete.replace(f"./{resources.name}/swingjs2.js.download", "https://landau3.byu.edu/swingjs2.js")
        for page in (incomplete, remote):
            files["details"].write_text(page, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "缺少官网输出结束部分"):
                archive(run, receipt, self.root)
            self.assertFalse((self.root / ARCHIVE).exists())

    def test_embedded_local_resource_must_be_retained_in_companion_directory(self):
        run, receipt, files, _ = self.prepare("official")
        details = files["details"]
        original = details.read_text(encoding="utf-8")
        for tag in (
            '<script src="./Other_files/missing.js"></script>',
            '<link rel="preload" as="script" href="./Other_files/missing.js">',
            '<img src="../Other_files/missing.png">',
            f'<img src="{self.parent.as_uri()}">',
            r'<img src="C:\Other_files\missing.png">',
            '<img src="//server/share/missing.png">',
            '<object data="./Other_files/missing.pdf"></object>',
            '<video poster="./Other_files/missing.png"></video>',
        ):
            with self.subTest(tag=tag):
                details.write_text(original + tag, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "outside its companion directory"):
                    archive(run, receipt, self.root)
                self.assertFalse((self.root / ARCHIVE).exists())

    def test_srcset_candidate_must_exist_and_navigation_links_are_allowed(self):
        run, receipt, files, resources = self.prepare("experiment")
        details = files["details"]
        photo = resources / "large.png"
        with details.open("a", encoding="utf-8") as html:
            html.write(f'<a href="./{resources.name}/instructions.html">Other page</a>'
                       '<link rel="canonical" href="./another-page.html">'
                       '<script src="https://landau3.byu.edu/optional.js"></script>'
                       '<img srcset="data:image/png;base64,AAAA 1x, '
                       f'./{quote(resources.name)}/large.png 2x">')
        with self.assertRaisesRegex(ValueError, "nonempty regular file"):
            archive(run, receipt, self.root)
        photo.write_bytes(b"synthetic image")
        archived = archive(run, receipt, self.root)
        self.assertEqual(archived["sha256"][(Path(resources.name) / photo.name).as_posix()], digest(photo))

    def test_companion_navigation_link_is_not_an_embedded_resource(self):
        run, receipt, files, _ = self.prepare("official", details_footer=False)
        details = files["details"]
        original = details.read_text(encoding="utf-8")
        details.write_text(original.replace('<link rel="stylesheet"', '<a'), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "no saved companion resources"):
            archive(run, receipt, self.root)
        self.assertFalse((self.root / ARCHIVE).exists())

    def test_base_href_must_keep_local_resource_resolution_in_same_directory(self):
        run, receipt, files, _ = self.prepare("experiment")
        details = files["details"]
        original = details.read_text(encoding="utf-8")
        details.write_text('<base href="../other-directory/">' + original, encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "base URL changes"):
            archive(run, receipt, self.root)
        details.write_text('<base href="./">' + original, encoding="utf-8")
        self.assertIn("sha256", archive(run, receipt, self.root))

    def test_positive_modulation_can_be_staged_without_a_formal_3d_archive(self):
        query = self.root / "query.json"
        write_json(query, {"k_folder": "LD_g1-6", "k_point": "LD, k10 (0,0,g)",
                           "parameters": {"g": "1/6"}, "nmod": 1, "ir": "LD1"})
        args = Namespace(parent=self.parent, daughter=None, method=2,
                         track="official", query=query, run_id="superspace")
        with self.assertRaisesRegex(ValueError, "three-dimensional"):
            start(args, self.root)
        args.track = "experiment"
        run = Path(start(args, self.root)["run"])
        self.assertTrue((run / "downloads").is_dir())
        self.assertFalse((self.root / ARCHIVE).exists())

    def test_official_capture_uses_fresh_root_even_if_historical_name_exists(self):
        run, receipt, _, _ = self.prepare("official")
        original = self.root / HISTORICAL_ARCHIVE / self.parent.name / "官网/Method1/GM1+_P1_SG139/subgroup.cif"
        original.parent.mkdir(parents=True)
        original.write_text("historic", encoding="utf-8")
        result = archive(run, receipt, self.root)
        self.assertTrue(Path(result["destination"]).is_relative_to(self.root / ARCHIVE))
        self.assertEqual(original.read_text(encoding="utf-8"), "historic")

    def test_completed_download_moves_before_the_same_name_is_used_again(self):
        run, _, _, _ = self.prepare("experiment")
        inbox = self.root / "Edge downloads"
        inbox.mkdir()
        source = inbox / "subgroup.cif"
        source.write_bytes(b"first simulated download")
        after = (datetime.now(timezone.utc) - timedelta(seconds=5)).isoformat()
        args = Namespace(run=run, inbox=inbox, browser_name=source.name, save_as=None,
                         slot="candidate-one", after=after)
        first = receive(args, self.root)
        self.assertFalse(source.exists())
        self.assertEqual(receive(args, self.root), first)
        source.write_bytes(b"second simulated download")
        with self.assertRaises(FileExistsError):
            receive(args, self.root)
        args.slot = "candidate-two"
        second = receive(args, self.root)
        self.assertFalse(source.exists())
        self.assertNotEqual(first["sha256"], second["sha256"])
        self.assertEqual(Path(first["destination"]).read_bytes(), b"first simulated download")

    def test_receive_rejects_stale_name_and_partial_file(self):
        run, _, _, _ = self.prepare("experiment")
        inbox = self.root / "Edge downloads"
        inbox.mkdir()
        source = inbox / "subgroup.cif"
        source.write_bytes(b"earlier simulated file")
        after = (datetime.now(timezone.utc) + timedelta(seconds=5)).isoformat()
        args = Namespace(run=run, inbox=inbox, browser_name=source.name, save_as=None,
                         slot="candidate", after=after)
        with self.assertRaisesRegex(ValueError, "predates"):
            receive(args, self.root)
        self.assertTrue(source.is_file())
        args.browser_name += ".crdownload"
        with self.assertRaisesRegex(ValueError, "marks the download complete"):
            receive(args, self.root)

    def test_receive_can_keep_the_browser_download_and_reuse_its_verified_copy(self):
        run, _, _, _ = self.prepare("official")
        inbox = self.root / "Browser downloads"
        inbox.mkdir()
        source = inbox / "subgroup (1).cif"
        source.write_bytes(b"completed browser export")
        after = (datetime.now(timezone.utc) - timedelta(seconds=5)).isoformat()
        evidence = {"tab_id": 4, "source_url": "https://landau3.byu.edu/isodistortform.php", "after": after}
        args = Namespace(run=run, inbox=inbox, browser_name=source.name, save_as="subgroup.cif",
                         slot="candidate", after=after, browser_file=evidence, keep_source=True)

        copied = receive(args, self.root)
        target = Path(copied["destination"])
        self.assertEqual(copied["transfer"], "verified_copy")
        self.assertEqual(target.read_bytes(), source.read_bytes())
        self.assertTrue(check_transfer_receipt(run, target, digest(source), "official"))
        self.assertEqual(receive(args, self.root), copied)
        source.write_bytes(b"a different browser export")
        with self.assertRaises(FileExistsError):
            receive(args, self.root)
        self.assertEqual(target.read_bytes(), b"completed browser export")

    def test_retry_cannot_move_a_download_with_a_pending_copy_receipt(self):
        run, _, _, _ = self.prepare("experiment")
        inbox = self.root / "Browser downloads"
        inbox.mkdir()
        source = inbox / "subgroup.cif"
        source.write_bytes(b"completed browser export")
        after = (datetime.now(timezone.utc) - timedelta(seconds=5)).isoformat()
        args = Namespace(run=run, inbox=inbox, browser_name=source.name, save_as=None,
                         slot="candidate", after=after, keep_source=True)

        with patch("capture.stage_files", side_effect=OSError("interrupted copy")):
            with self.assertRaisesRegex(OSError, "interrupted copy"):
                receive(args, self.root)
        args.keep_source = False
        with self.assertRaisesRegex(FileExistsError, "already assigned"):
            receive(args, self.root)
        self.assertTrue(source.is_file())
        args.keep_source = True
        self.assertEqual(receive(args, self.root)["transfer"], "verified_copy")
        self.assertTrue(source.is_file())

    def test_receive_rejects_a_download_that_changes_during_hashing(self):
        run, _, _, _ = self.prepare("experiment")
        inbox = self.root / "Browser downloads"
        inbox.mkdir()
        source = inbox / "subgroup.cif"
        source.write_bytes(b"browser export")
        after = (datetime.now(timezone.utc) - timedelta(seconds=5)).isoformat()
        args = Namespace(run=run, inbox=inbox, browser_name=source.name, save_as=None,
                         slot="candidate", after=after, keep_source=True)

        def change_source_during_hash(path):
            if path == source:
                path.write_bytes(b"browser export with a new size")
            return digest(path)

        with patch("capture.digest", side_effect=change_source_during_hash):
            with self.assertRaisesRegex(ValueError, "changed while verifying"):
                receive(args, self.root)
        self.assertTrue(source.is_file())
        self.assertFalse((run / "download_receipts" / "candidate" / "subgroup.cif.json").exists())

    def test_archive_rejects_bytes_changed_after_receiving(self):
        run, receipt, files, _ = self.prepare("official")
        inbox = self.root / "Edge downloads"
        inbox.mkdir()
        source = inbox / "subgroup.cif"
        source.write_bytes(files["cif"].read_bytes())
        after = (datetime.now(timezone.utc) - timedelta(seconds=5)).isoformat()
        moved = receive(Namespace(run=run, inbox=inbox, browser_name=source.name, save_as=None,
                                  slot="candidate", after=after), self.root)
        path = Path(moved["destination"])
        files["cif"] = path
        payload = json.loads(receipt.read_text(encoding="utf-8"))
        payload["files"]["cif"] = path.relative_to(run).as_posix()
        receipt.write_text(json.dumps(payload), encoding="utf-8")
        with path.open("ab") as handle:
            handle.write(b"# changed download bytes\n")

        with self.assertRaisesRegex(ValueError, "differs from the browser transfer receipt"):
            archive(run, receipt, self.root)
        self.assertFalse((self.root / ARCHIVE).exists())

    def test_explicit_cif_block_freezes_exact_upload_and_preserves_original(self):
        first = ("data_first\r\n" + CELL.replace("\n", "\r\n") + "\r\n").encode()
        second = b"data_second\n" + CELL.encode()
        self.parent.write_bytes(b"data_notes\n_note\n;\ndata_fake\n;\n" + first + second)
        before = digest(self.parent)
        args = Namespace(parent=self.parent, daughter=None, method=1, track="experiment",
                         query=None, run_id="blocks")
        with self.assertRaisesRegex(ValueError, "Select one independent CIF structure block"):
            start(args, self.root)
        args.parent_block = "first"
        job = start(args, self.root)
        actual = Path(job["upload_paths"]["parent"])
        self.assertEqual(actual.read_bytes(), first)
        self.assertEqual(job["parent"]["upload_sha256"], digest(actual))
        self.assertEqual(before, digest(self.parent))

    def test_method3_reciprocal_point_group_can_omit_centering(self):
        listing = self.root / "method3.html"
        reciprocal = "Subgroup: point group 4/mmm, basis of reciprocal lattice = (0,1,1),(1,0,1),(1,1,0)"
        query = {"point_group": "4/mmm", "lattice": "reciprocal", "centering": "P",
                 "basis": [[0, 1, 1], [1, 0, 1], [1, 1, 0]]}
        listing.write_text(f"<p>\n{reciprocal}\n</p>", encoding="utf-8")
        check_method3_context(query, Page(listing))
        for mismatched in ({"point_group": "mmm"}, {"centering": "I"}):
            with self.subTest(mismatched=mismatched), self.assertRaisesRegex(ValueError, "different group"):
                check_method3_context({**query, **mismatched}, Page(listing))

        direct = "Subgroup: 139 I4/mmm, basis of lattice = (1,0,0),(0,1,0),(0,0,1)"
        query = {"space_group": 139, "lattice": "direct", "centering": "I",
                 "basis": [[1, 0, 0], [0, 1, 0], [0, 0, 1]]}
        listing.write_text(f"<p>\n{direct}\n</p>", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "must report its centering"):
            check_method3_context(query, Page(listing))
        listing.write_text(f"<p>\n{direct}, I centering\n</p>", encoding="utf-8")
        check_method3_context(query, Page(listing))
        with self.assertRaisesRegex(ValueError, "different group"):
            check_method3_context({**query, "space_group": None, "point_group": "139 I4/mmm"}, Page(listing))

    def test_method4_archives_both_pages_and_the_exact_submitted_daughter(self):
        source_run, _, _, _ = self.prepare("experiment")
        original = self.parent.read_text(encoding="utf-8")
        atom_sites = (
            "\n_space_group_IT_number 139\nloop_\n_atom_site_label\n_atom_site_type_symbol\n"
            "_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nEu1 Eu 0 0 0\n"
        )
        self.parent.write_text(original + atom_sites, encoding="utf-8")
        daughter = self.root / "New daughter.cif"
        daughter.write_text("data_daughter\n" + CELL + atom_sites, encoding="utf-8")
        query = {"case_folder": "zero-control", "basis": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                 "origin": ["0", "0", "0"], "matching": "nearest"}
        query_path = self.root / "query.json"
        write_json(query_path, query)
        run = Path(start(Namespace(parent=self.parent, daughter=daughter, method=4,
                                   track="official", query=query_path, run_id="decompose"), self.root)["run"])
        downloads = run / "downloads"
        shutil.copytree(source_run / "downloads", downloads, dirs_exist_ok=True)
        row = "Subgroup: " + IDENTITY
        structures = (
            f"Space group: 139 I4/mmm,\nLattice parameters: {LATTICE}\n"
            "Default space-group preferences: standard\nEu1 2a (0,0,0),\n"
            "Include strain, displacive ALL distortions\n"
            f"Distorted structure: \nSpace group: 139 I4/mmm,\nLattice parameters: {LATTICE}\n"
            "Atomic positions:\nEu1 2a (0,0,0)\n\n"
        )
        for name, title in ((METHOD4_BASIS, "distorted structure (basis)"), (DISTORTION_PAGE, "distortion")):
            companion = (downloads / name).stem + "_files"
            (downloads / companion).mkdir()
            (downloads / companion / "docs.css").write_text("/* synthetic */", encoding="utf-8")
            (downloads / name).write_text(
                '<!-- saved from url=(0042)https://landau3.byu.edu/isodistortform.php -->\n'
                f'<title>ISODISTORT: {title}</title>\n<link rel="stylesheet" href="./{companion}/docs.css">\n'
                f"{structures}{row}\n"
                f'<input name="orderparam" value="{row}"><input name="origintype" value="method4">'
                f'<input name="lattparam" value="{LATTICE}">',
                encoding="utf-8",
            )
        receipt = run / "receipt.json"
        write_json(receipt, {
            "source_url": "https://landau3.byu.edu/isodistortform.php",
            "uploaded_parent": self.parent.name, "candidate_row": row, "submitted_query": query,
            "basis_page": f"downloads/{METHOD4_BASIS}", "result_page": f"downloads/{DISTORTION_PAGE}",
            "files": {kind: f"downloads/{name}" for kind, name in RESULT_FILES.items()},
        })

        result = archive(run, receipt, self.root)
        self.assertEqual(Path(result["destination"]).name, "zero-control")
        self.assertEqual(result["sha256"]["daughter.cif"], digest(daughter))
        self.assertTrue({DISTORTION_PAGE, METHOD4_BASIS} <= set(result["sha256"]))
        self.assertEqual(archive(run, receipt, self.root), result)

    def test_method4_round_trip_requires_same_session_and_verifies_source_again(self):
        session = "round-trip"
        run, receipt, files, _ = self.prepare("experiment", session)
        mode = "I4/mmm[0,0,0]GM1+(a)[Eu1:a:dsp]A1(a)"
        cif = files["cif"].read_text(encoding="utf-8").replace("_iso_displacivemode_number 0",
                                                               "_iso_displacivemode_number 1")
        cif += f"loop_\n_iso_displacivemode_ID\n_iso_displacivemode_label\n_iso_displacivemode_value\n 1 {mode} 0.1\n"
        with files["isoviz"].open("a", encoding="utf-8") as handle:
            handle.write("!displacivemodelist\n1 1 0.1 1.0 1 GM1+[Eu1:a:dsp]A1(a)\n")
        with files["topas"].open("a", encoding="utf-8") as handle:
            handle.write(f"prm a1 0.1 '{mode}\n")
        with files["details"].open("a", encoding="utf-8") as handle:
            handle.write(f"<pre>\n{mode} normfactor = 1.0\n[0,0,0]GM1+(a)[Eu1:a:dsp]A1(a) 0.1 0.1 0.0\n</pre>")
        inbox = self.root / "Downloads"
        inbox.mkdir()
        (inbox / "subgroup.cif").write_text(cif, encoding="utf-8")
        source_created = json.loads((run / "run.json").read_text(encoding="utf-8"))["created_at"]
        transfer = receive(Namespace(run=run, inbox=inbox, browser_name="subgroup.cif", save_as=None,
                                     after=source_created, slot="daughter-source"), self.root)
        source_file = Path(transfer["destination"])
        source_input = json.loads(receipt.read_text(encoding="utf-8"))
        source_input["files"]["cif"] = source_file.relative_to(run).as_posix()
        source_receipt = run / "source.json"
        write_json(source_receipt, source_input)
        archive(run, source_receipt, self.root)

        query = self.root / "query.json"
        write_json(query, {"case_folder": "decompose", "basis": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                           "origin": "auto", "matching": "nearest"})
        args = Namespace(parent=self.parent, daughter=None, daughter_from_capture=source_receipt, method=4,
                         query=query, run_id="decompose", session=session, track="experiment")
        with self.assertRaisesRegex(ValueError, "Method 4 experiment"):
            start(Namespace(**{**vars(args), "track": "official"}), self.root)
        with self.assertRaisesRegex(ValueError, "same named session"):
            start(Namespace(**{**vars(args), "session": "different"}), self.root)
        transfer_file = run / "download_receipts/daughter-source/subgroup.cif.json"
        original_receipt = transfer_file.read_bytes()
        transfer_file.write_text(json.dumps({**transfer, "after": "2000-01-01T00:00:00+00:00"}), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "browser export from its source run"):
            start(args, self.root)
        transfer_file.write_bytes(original_receipt)
        job = start(args, self.root)
        self.assertEqual(job["upload_paths"]["daughter"], str(source_file))
        self.assertEqual(job["daughter"]["capture_origin"]["published_nonzero_amplitudes"], {mode: "0.1"})
        with self.assertRaisesRegex(ValueError, "cannot be uploaded as an original CIF"):
            start(Namespace(**{**vars(args), "daughter": source_file, "daughter_from_capture": None}), self.root)

        target = Path(job["run"])
        (target / "downloads/result.html").write_text("<title>ISODISTORT: distortion</title>", encoding="utf-8")
        write_json(target / "receipt.json", {"source_url": source_input["source_url"],
                   "uploaded_parent": self.parent.name, "result_page": "downloads/result.html"})
        with self.assertRaisesRegex(ValueError, "browser-saved result page"):
            archive(target, target / "receipt.json", self.root)

        with source_file.open("a", encoding="utf-8") as handle:
            handle.write("# changed after registration\n")
        with self.assertRaisesRegex(ValueError, "does not match the verified source export"):
            archive(target, target / "receipt.json", self.root)
        self.assertFalse((self.root / ARCHIVE).exists())


if __name__ == "__main__":
    unittest.main()
