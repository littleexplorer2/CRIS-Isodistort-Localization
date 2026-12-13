---
name: isodistort-browser-capture
description: Collect actual BYU ISODISTORT CIF, IsoVIZ, TOPAS and Complete modes details files in the Codex built-in browser and archive them with the local capture scripts.
disable-model-invocation: true
---

# ISODISTORT browser capture

Use the Codex built-in browser `@Browser` (`iab`) for ISODISTORT collection and live verification,
including the local confirmation page. Read the [project rules](../../../AGENTS.md) for standing
authorization, the [capture workflow](../../../docs/AGENT_CAPTURE_WORKFLOW.md) for browser
controls and handoffs, and the [collector README](../../../README.md) for commands and archives.
Review the archived HTML for the requested Method in `webpage_info/`.

## Coordination

Apply the models, reasoning efforts and speed in the [role assignment](../../../docs/AGENT_CAPTURE_WORKFLOW.md#智能体分工).
The collector controls the browser, the reviewer checks results and issues, and the primary
agent coordinates them and sends [progress briefs](../../../docs/AGENT_CAPTURE_WORKFLOW.md#采集进度简报)
in the current Codex chat every five minutes while collection is active.

## Resume a registered Method 2 campaign

Start with [the recovery procedure](../../../docs/AGENT_CAPTURE_WORKFLOW.md#中断时的自动恢复顺序).
Keep the active campaign directory, approved inputs and inbox. Use the existing
`iab_capture.py --session <session>` worker, loopback receiver and a single
`iab_browser.js` driver in the Terra thread. Check startup verification output and
current heartbeat before sending website requests. Reuse the frozen roster and
receipts. Recover missing roles only. Treat a prior handoff as historical until
the current host state is checked. Respect any active takeover or access restriction.

If the worker, browser or transport fails, apply the
[download and page checks](../../../docs/AGENT_CAPTURE_WORKFLOW.md#下载和官网异常恢复).
Keep the ticket across a transient timeout, retry the local GET, and use
`driver.reconnect(newUrl)` when the receiver changes. Rejoin an active `run()`
on the existing driver. A blank page or a partial download leaves the candidate open.
Do not launch parallel collectors on the same campaign.

When cleanup must wait for independent review, start with `--defer-cleanup` and
verify the persistent setting. Stop progress reports on pause, interruption requiring
the user, or completion. Run Astra once the entire scope has closed, with a separate
investigation during capture only for unresolved complex issues. Follow the
[cleanup procedure](../../../docs/AGENT_CAPTURE_WORKFLOW.md#整点归档和清理)
after the required review. Preserve formal results, receipts and unrelated files.

## Start a new capture

1. Confirm the track, original CIF, Method, settings, and requested candidate scope. Use
   a choice question when the request and the active download plan leave a decision open.
2. Use `capture.py start`. Send the browser agent the run path, file fingerprint, explicit
   CIF to choose, Method and query settings. Start again from the upload page when changing
   materials. Verify the uploaded filename and the parent information on the search page.
3. Bind the `iab` tab and verify its origin, page role, parent and candidate before export.
   Use direct_export for the verified Method 2 form. For manual saves choose the exact project slot.
   Never use the system download folder. Check the existing receipt and response before resending. Preserve the modes
   details page and its resource folder. Use the host handoff flow on the same tab when required.
4. Use the batch confirmation page or `capture.py archive` for intake checks and archival.
   Send the receipts and file locations to the reviewer through the primary agent. Resolve
   ambiguity or failure before reporting completion. Keep website files outside the CRIS
   calculation chain.
