const assert = require("node:assert/strict");
const { readFileSync } = require("node:fs");
const { join } = require("node:path");
const { test } = require("node:test");
const { runInNewContext } = require("node:vm");

// Exercise the shipped browser logic with recorded-shape CDP events, without a live browser.
const source = readFileSync(join(__dirname, "iab_browser.js"), "utf8");
const driver = "return { run, status, reconnect, close };";
assert.ok(source.includes(driver));
const create = runInNewContext(source.replace(driver, "return { resultFailure, downloadResponse };") +
  "\ncreateIsodistortCapture;", { URL, cua: { createBrowserTab: async () => ({}) } });
const helpers = create("http://127.0.0.1:54321/fixture");
const url = "https://landau3.byu.edu/isodistortform.php";
const localUrl = "http://127.0.0.1:54321/fixture";
function receiverFixture({ fail = "", stale = false } = {}) {
  let loads = 0;
  const events = [];
  const createLiveDriver = runInNewContext(source + "\ncreateIsodistortCapture;", {
    URL, setTimeout, cua: { createBrowserTab: async (_, address) => {
      events.push(address);
      let here = address;
      return {
        playwright: { evaluate: async fn => String(fn).includes("#state") ? {
          url: here, state: JSON.stringify({ heartbeat: stale ? 1 : Date.now() / 1000,
            action: { kind: "waiting", reason: "test" }, groups_archived: 1 }), reply: "{}",
        } : here },
        goto: async target => {
          loads++;
          if (fail && loads === 1) throw new Error(fail);
          here = target;
        },
        reload: async () => { loads++; },
        close: async () => {},
      };
    } },
  });
  return { driver: createLiveDriver(localUrl), events, loads: () => loads };
}

test("overlapping run calls share a single slice and release the guard on return", async () => {
  const f = receiverFixture();
  const driver = await f.driver;
  const a = driver.run();
  const b = driver.run();
  await Promise.all([a, b]);
  assert.equal(f.loads(), 1);
  await driver.run();
  assert.equal(f.loads(), 2);
});

test("only the active receiver sets the decoded limit, including after a legacy worker restart", async () => {
  let declared;
  const fixture = runInNewContext(source.replace(driver,
    "return { run, status, packed, limit: () => maxEventBytes };") + "\ncreateIsodistortCapture;", {
    URL, Buffer, cua: { createBrowserTab: async (_, address) => {
      let here = address;
      return {
        playwright: { evaluate: async fn => String(fn).includes("#state") ? {
          url: here, state: JSON.stringify({ heartbeat: Date.now()/1000, action: { kind: "waiting" },
            event_limit_bytes: declared }), reply: "{}",
        } : here },
        goto: async target => { here = target; }, reload: async () => {},
      };
    } },
  });
  const api = await fixture(localUrl);
  await api.status();
  assert.equal(api.limit(), 64 * 1024 * 1024);
  declared = 128 * 1024 * 1024;
  await api.status();
  assert.equal(api.limit(), declared);
  const sample = { html: "一份完整原件" };
  declared = Buffer.byteLength(JSON.stringify(sample));
  await api.status();
  assert.equal((await api.packed(sample)).bytes.length, declared);
  declared--;
  await api.status();
  await assert.rejects(api.packed(sample), /Preserve the complete evidence/);
  for (declared of [0, -1, null, "wrong", 128.5, 145 * 1024 * 1024]) {
    await assert.rejects(api.run(), /Invalid receipt worker event limit/);
  }
});

test("a failed loopback GET can retry but an access denial cannot", async () => {
  const f = receiverFixture({ fail: "net::ERR_EMPTY_RESPONSE" });
  assert.equal((await (await f.driver).run()).reason, "test");
  assert.equal(f.loads(), 2);
  const denied = receiverFixture({ fail: "permission denied" });
  const driver = await denied.driver;
  await assert.rejects(driver.run(), /permission denied/);
  assert.equal(denied.loads(), 1);
  assert.equal((await driver.run()).reason, "test");
});

test("a connection timeout on the local receiver rebinds without controlling the error tab", async () => {
  const f = receiverFixture({ fail: "net::ERR_CONNECTION_TIMED_OUT" });
  const result = await (await f.driver).run();
  assert.equal(result.reason, "test");
  assert.deepEqual(f.events, [localUrl, localUrl + "?status=1"]);
});

test("a receiver outage inside a candidate never creates an official failure or exposes its URL", async () => {
  const posts = [];
  let here = localUrl;
  let pageLoads = 0;
  const offline = new Error("Browser cannot open " + localUrl + " net::ERR_CONNECTION_TIMED_OUT");
  const build = runInNewContext(source.replace(driver, [
    "collectCandidate = async () => (await refresh()).state;",
    "post = async (_, kind) => { posts.push(kind); return { action: { kind: 'done' } }; };",
    driver,
  ].join("\n")) + "\ncreateIsodistortCapture;", { URL, posts, cua: {
    createBrowserTab: async () => {
      if (++pageLoads !== 1) throw offline;
      return { goto: async target => { here = target; },
        reload: async () => { throw offline; },
        playwright: { evaluate: async fn => String(fn).includes("#state") ? {
          url: here, state: JSON.stringify({ action: { kind: "candidate", id: "item" }, heartbeat: Date.now()/1000 }),
          reply: "{}",
        } : here },
      };
    },
  } });
  const outcome = await (await build(localUrl)).run();
  assert.equal(outcome.reason, "receipt_transport");
  assert.equal(JSON.stringify(outcome).includes(localUrl), false);
  assert.deepEqual(posts, []);
});

test("a replaced receiver must be a live, exact loopback address", async () => {
  const f = receiverFixture();
  const driver = await f.driver;
  await assert.rejects(driver.reconnect("https://other.example/path"), /127.0.0.1/);
  await assert.rejects(driver.reconnect(localUrl + "?foo"), /127.0.0.1/);
  assert.equal(f.events.length, 1);
  await driver.reconnect("http://127.0.0.1:54322/second");
  assert.equal(f.events.length, 2);
  const dead = await receiverFixture({ stale: true }).driver;
  await assert.rejects(dead.reconnect(localUrl), /heartbeat/);
});

test("reconnecting preserves partially sent evidence and rejects a different candidate or reply", async () => {
  const pending = { ticket: "test-ticket", sha256: "abc", index: 2, action: "point:ir:1",
                    parent: "input", row: "frozen row" };
  const state = { heartbeat: Date.now()/1000, action: { kind: "candidate", id: pending.action,
                  parent: { sha256: pending.parent }, row: "other row" } };
  let reply = {};
  const bind = runInNewContext(source.replace(driver, "session.pending = stored; " + driver) +
    "\ncreateIsodistortCapture;", { URL, stored: pending, cua: { createBrowserTab: async (_, address) => ({
      playwright: { evaluate: async () => ({ url: address, state: JSON.stringify(state),
                                             reply: JSON.stringify(reply) }) },
      close: async () => {},
    }) } });
  const instance = await bind(localUrl);
  await assert.rejects(instance.reconnect(localUrl), /pending browser evidence/);
  await assert.rejects(instance.close(), /pending evidence/);
  state.action.row = pending.row;
  assert.equal((await instance.reconnect(localUrl)).pending, pending.ticket);
  state.action.id = "point:ir:2";
  reply = { ticket: pending.ticket, sha256: "different" };
  await assert.rejects(instance.reconnect(localUrl), /pending browser evidence/);
  reply.sha256 = pending.sha256;
  assert.equal((await instance.reconnect(localUrl)).pending, pending.ticket);
  assert.equal(pending.index, 2);
});
const intent = { export_url: url, browser: { frame_id: "origin-frame", after: "2026-12-12T12:00:00Z" } };
const request = (requestId, frameId = "origin-frame", verb = "POST", requestUrl = url) => ({
  method: "Network.requestWillBeSent",
  params: { type: "Document", requestId, frameId, request: { method: verb, url: requestUrl } },
});
const response = (requestId, status, headers = {}) => ({
  method: "Network.responseReceived", params: { requestId, response: { url, status, headers } },
});
const network = (...pages) => ({
  cursor: 0, requests: new Set(), cdp: { readEvents: async ({ afterSequence }) => {
    const page = pages[afterSequence];
    return { cursor: afterSequence + 1, hasMore: afterSequence + 1 < pages.length, ...page };
  } },
});

test("a long details transfer yields at a block boundary and resumes with the original ticket", async () => {
  const stored = { kind: "details", ticket: "ticket", sha256: "digest", index: 2,
    action: "point:ir:1", parts: ["one","two","three"], codec: "raw" };
  let reply = {};
  let time = 0;
  let acknowledgements = 0;
  const clicks = [];
  const binder = runInNewContext(source.replace(driver, "session.pending = stored; " + driver) +
    "\ncreateIsodistortCapture;", { URL, stored, Date: { now: () => time }, cua: {
      createBrowserTab: async (_, address) => {
        let current = address;
        return {
          playwright: {
            evaluate: async fn => String(fn).includes("#state")
              ? { url: current, state: JSON.stringify({ heartbeat: time/1000, action: { kind: "done" } }),
                  reply: JSON.stringify(reply) } : String(fn).includes("#data") ? 5 : current,
            locator: field => ({ click: async () => {}, press: async () => {}, fill: async value => {
              if (field === "#part") clicks.push(value);
            }, textContent: async () => ++acknowledgements === 1 ? "ticket 2/3" : "ticket 3/3" }),
            getByRole: () => ({ click: async () => { reply = { ticket: "ticket", sha256: "digest", ok: true }; } }),
          },
          clipboard: { writeText: async () => {} }, goto: async to => { current = to; time += 1800; },
          reload: async () => {},
        };
      },
    }, setTimeout });
  const active = await binder(localUrl);
  const first = await active.run({ milliseconds: 1000 });
  assert.equal(first.reason, "evidence_transfer");
  assert.equal(first.next_part, 3);
  assert.equal(stored.index, 2);
  assert.equal((await active.run()).action, "done");
  assert.deepEqual(clicks, ["3"]);
  assert.equal(acknowledgements, 2);
});

test("an accepted final block with a lost POST response is recovered by ticket without resubmission", async () => {
  const stored = { kind: "details", ticket: "last-ticket", sha256: "digest", index: 1,
    action: "point:ir:1", parts: ["first","last"], codec: "raw" };
  let reply = {};
  let sent = 0;
  const opened = [];
  const binder = runInNewContext(source.replace(driver, "session.pending = stored; " + driver) +
    "\ncreateIsodistortCapture;", { URL, stored, cua: {
      createBrowserTab: async (_, address) => {
        opened.push(address);
        let current = address;
        let failed = false;
        return {
          playwright: {
            evaluate: async fn => {
              assert.equal(failed, false);
              return String(fn).includes("#state")
                ? { url: current, state: JSON.stringify({ heartbeat: Date.now()/1000, action: { kind: "done" } }),
                    reply: JSON.stringify(reply) } : String(fn).includes("#data") ? 4 : current;
            },
            locator: () => ({ click: async () => {}, press: async () => {}, fill: async () => {} }),
            getByRole: () => ({ click: async () => {
              sent++;
              reply = { ticket: "last-ticket", sha256: "digest", ok: true };
              failed = true;
              throw new Error("net::ERR_CONNECTION_TIMED_OUT");
            } }),
          },
          clipboard: { writeText: async () => {} }, goto: async to => { current = to; },
          reload: async () => {}, close: async () => { assert.fail("Must leave the inaccessible tab alone"); },
        };
      },
    } });
  assert.equal((await (await binder(localUrl)).run()).action, "done");
  assert.equal(sent, 1);
  assert.deepEqual(opened, [localUrl, localUrl + "?ticket=last-ticket"]);
});

test("visible failures are recognized without treating structural numbers as HTTP errors", async () => {
  const { resultFailure } = await helpers;
  assert.equal(resultFailure("HTTP ERROR 403"), "forbidden");
  assert.equal(resultFailure("408 Request Timeout"), "temporary_http");
  assert.equal(resultFailure("HTTP error 429"), "rate_limited");
  assert.equal(resultFailure("Displacement index 503\nVolume 504 Angstrom³"), undefined);
});

test("a slow initial navigation and a growing details page keep the same submission across slices", async () => {
  let now = 0;
  let submissions = 0;
  let ready = false;
  const page = { id: "2", playwright: { evaluate: async () => ({
    ready: ready ? "complete" : "loading", details: ready, detailsTitle: true, url,
    detailsLength: now, text: "mode table",
  }) }, capabilities: { get: async () => ({ send: async () => ({
    frameTree: { frame: { id: "frame", loaderId: "loader", url } },
  }) }) } };
  const origin = { id: "1", playwright: { locator: () => ({
    getAttribute: async () => "_blank", getByRole: () => ({ click: async () => { submissions++; } }),
  }) } };
  class Clock extends Date { static now() { return now; } }
  const createTest = runInNewContext(source.replace(driver,
    "return { poll: (candidate, stop) => { transferDeadline = stop; return formResult(origin, 'form', 'details', candidate); } };") +
    "\ncreateIsodistortCapture;", { URL, Date: Clock, origin,
      setTimeout: fn => { now += 10000; fn(); },
      cua: {
        createBrowserTab: async () => ({}), getTab: async () => page,
        listTabs: async () => submissions === 0 ? [origin] :
          [origin, { id: "2", url: now < 50000 ? "about:blank" : url }],
      } });
  const api = await createTest(localUrl);
  const candidate = { id: "point:ir:1", row: "original", parent: { sha256: "parent" } };
  assert.equal(await api.poll(candidate, 40000), null);
  await assert.rejects(api.poll({ ...candidate, row: "different" }, 70000), /pending details/i);
  assert.equal(await api.poll(candidate, 90000), null);
  assert.equal(await api.poll(candidate, 160000), null);
  ready = true;
  const response = await api.poll(candidate, 200000);
  assert.equal(response.tab, page);
  assert.equal(response.page.details, true);
  assert.equal(submissions, 1);
});

test("export sends the verified form to the direct worker without any browser download", async () => {
  const steps = [];
  const action = { id: "item", row: "one" };
  const page = { id: "2", playwright: {
    waitForEvent: () => assert.fail("unexpected browser download"),
    locator: () => assert.fail("unexpected browser submit"),
  } };
  const build = runInNewContext(source.replace(driver, [
    "pickOutput = async (_, choice) => { steps.push(choice); };",
    "readPage = async () => ({ url, distortion: true, distortionRow: 'one' });",
    "packet = async () => ({ source_url: url, html: 'live-form' });",
    "post = async (item, kind, fields) => { steps.push(kind); return { action: item, fields }; };",
    "return { startDownload };",
  ].join("\n")) + "\ncreateIsodistortCapture;", { URL, steps, url, cua: {
    createBrowserTab: async () => ({}),
  } });
  const api = await build(localUrl);
  const state = await api.startDownload(action, page, "isoviz");
  assert.deepEqual(steps, ["isovizdistortion", "direct_export"]);
  assert.equal(state.fields.page.html, "live-form");
  assert.equal(state.fields.row, action.row);
  assert.equal(state.fields.role, "isoviz");
  await assert.rejects(api.startDownload({ ...action, row: "other" }, page, "cif"), /changed/);
  assert.equal(steps.filter(key => key === "direct_export").length, 1);
});

test("a one-step recovery stops at each receipt, click or pending transfer", async () => {
  const steps = [];
  const action = { id: "c", row: "row", kind: "candidate", details: false, received: [] };
  const build = runInNewContext(source.replace(driver, [
    "refreshLocal = async () => ({ state: { action } });",
    "openCandidate = async () => ({ tab: {} });",
    "pickOutput = async () => {};",
    "formResult = async () => ({ tab: {} });",
    "packet = async () => ({});",
    "post = async (_, kind) => { steps.push(kind); action.details = true; return { action }; };",
    "startDownload = async (_, tab, role) => { steps.push(role); action.intent = { role }; return { action }; };",
    "inspectDownload = async () => { steps.push('inspect'); return { action: { kind: 'done' } }; };",
    "return { run, stage: () => { session.pending = { ticket: 'transfer', sha256: 'sha', parts: [] };",
    "refreshLocal = async () => ({ state: { action }, reply: { ticket: 'transfer', sha256: 'sha', ok: true } }); } };",
  ].join("\n")) + "\ncreateIsodistortCapture;", { URL, steps, action, cua: { createBrowserTab: async () => ({}) } });
  const api = await build(localUrl);
  const once = () => api.run({ maxSteps: 1 });
  await once();
  assert.deepEqual(steps, ["details"]);
  api.stage();
  await once();
  assert.deepEqual(steps, ["details"]);
  await once();
  assert.deepEqual(steps, ["details", "cif"]);
  await once();
  assert.deepEqual(steps, ["details", "cif", "inspect"]);
});

test("only the matching POST and frame can set retry status across event pages", async () => {
  const { downloadResponse } = await helpers;
  const trace = network({ events: [
    request("other-frame", "another-frame"), response("other-frame", 403),
    request("wrong-method", "origin-frame", "GET"), response("wrong-method", 429),
    request("wrong-url", "origin-frame", "POST", url + "?other"), response("wrong-url", 408),
    request("matching"),
  ] }, { events: [response("matching", 429, { "rEtRy-AfTeR": "317" })] });
  const outcome = await downloadResponse(intent, trace);
  assert.equal(trace.cursor, 2);
  assert.equal(outcome.code, "rate_limited");
  assert.equal(outcome.page.http_status, 429);
  assert.equal(outcome.page.after, intent.browser.after);
  assert.equal(outcome.retry_after_seconds, 317);
});

test("truncated events do not establish export success", async () => {
  const { downloadResponse } = await helpers;
  const dropped = network({ events: [request("matching"), response("matching", 200)], truncated: true });
  assert.equal(await downloadResponse(intent, dropped), null);
  assert.equal(dropped.gap, true);
  assert.equal(dropped.responseObserved, undefined);
  const intact = network({ events: [request("matching"), response("matching", 200)] });
  assert.equal(await downloadResponse(intent, intact), null);
  assert.equal(intact.responseObserved, true);
});

test("a disappeared temporary file needs a fresh check of the same attempt and a verified live candidate", async () => {
  const latest = { id: "row-1", kind: "candidate", row: "candidate", intent: {
    role: "isoviz", status: "check_browser_download", new_tab: true, targets_before: [1, 2],
    browser: { tab_id: 2, after: "stamp", source_url: url, frame_id: "f", loader_id: "l" }, export_url: url,
  } };
  let row = latest.row;
  const page = { playwright: { evaluate: async () => ({ url, distortion: true, distortionRow: row }) },
    capabilities: { get: async () => ({ send: async () => ({ frameTree: { frame: {id: "f", loaderId: "l"} } }) }) } };
  const build = runInNewContext(source.replace(driver,
    "post = async (_, kind, fields) => ({kind,...fields}); return { inspectDownload };") +
    "\ncreateIsodistortCapture;", { URL, cua: { createBrowserTab: async () => ({}), getTab: async () => page,
      listTabs: async () => [{ id: "2", url }, { id: "3", url: "about:blank" }] } });
  const { inspectDownload } = await build(localUrl);
  const proof = { observed_at: Date.now() / 1000, pending: true, live: true, same_attempt: true, action: latest.id,
    role: "isoviz", after: "stamp", missing: true, status: "check_browser_download", new_count: 0, partial_count: 0 };
  for (const patch of [null, { observed_at: 1 }, { after: "earlier" }, { new_count: 1 }, { partial_count: 1 },
                       { action: "row-2" }, { role: "cif" }, { live: false }, { missing: false }]) {
    const result = await inspectDownload(latest, patch ? { ...proof, ...patch } : null);
    assert.equal(result.action?.reason, "check_export_outcome");
  }
  assert.equal((await inspectDownload(latest, proof)).kind, "download_missing");
  row = "different candidate";
  assert.equal((await inspectDownload(latest, proof)).code, "download_unresolved");
});

test("correlated server response identifies a forbidden, timed out or unknown failed export", async () => {
  const { downloadResponse } = await helpers;
  for (const [status, code] of [[403, "forbidden"], [408, "temporary_http"], [404, "download_unresolved"]]) {
    const outcome = await downloadResponse(intent, network({ events: [request("matching"), response("matching", status)] }));
    assert.equal(outcome.code, code);
    assert.equal(outcome.page.http_status, status);
  }
});
