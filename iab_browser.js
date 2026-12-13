// Load in the documented Codex computer-use REPL after selecting the IAB.
const createIsodistortCapture = async function (receiverUrl, { observedParentTabId } = {}) {
  function receiptAddress(value) {
    const address = new URL(value);
    if (address.protocol !== "http:" || address.hostname !== "127.0.0.1" ||
        address.username || address.password || !address.port || address.href !== value ||
        address.search || address.hash || !/^\/[A-Za-z0-9_-]+$/.test(address.pathname)) {
      throw new Error("Use the exact current 127.0.0.1 receipt URL");
    }
    return address;
  }
  let receiverOrigin = receiptAddress(receiverUrl);
  let receiver = await cua.createBrowserTab("iab", receiverUrl, { visible: false });
  const officialHome = "https://landau3.byu.edu/isodistort.php";
  const kForm = 'form:has(select[name="kvec1"])';
  const irForm = 'form:has(select[name="irrep1"])';
  const opdForm = 'form:has(input[name="orderparam"]:not([type="hidden"]))';
  const outputForm = 'form:has(input[type="radio"][name="origintype"][value="completemodesdetails"])';
  const fields = { a: "kparam11", b: "kparam21", g: "kparam31" };
  const outputs = { cif: "structurefile", isoviz: "isovizdistortion", topas: "topas" };
  const maxParts = 768;
  const partChars = 262144;
  const legacyLimit = 64 * 1024 * 1024;
  let maxEventBytes = legacyLimit;
  function eventLimit(state) {
    const bytes = state.event_limit_bytes === undefined ? legacyLimit : state.event_limit_bytes;
    if (!Number.isSafeInteger(bytes) || bytes < 1 || bytes > maxParts * partChars * 3 / 4) {
      throw new Error("Invalid receipt worker event limit");
    }
    return bytes;
  }
  const ownerTabs = new Set();
  const observedNetwork = new Set();
  const session = { parent: null, menu: null, list: null, distortion: null, pending: null, download: null };
  const counts = { official_submissions: 0, receipt_parts: 0 };

  const pause = ms => new Promise(resolve => setTimeout(resolve, ms));
  const compact = value => String(value || "").replace(/\s+/g, "");
  const idOf = tab => Number(tab.id);
  const keyOf = action => action.point + ":" + action.option?.ir;
  const official = url => {
    const source = new URL(url);
    return source.origin === "https://landau3.byu.edu" &&
      /^\/isodistort(?:form|uploadfile)?\.php$/.test(source.pathname);
  };
  const hash = async bytes => Buffer.from(await crypto.subtle.digest("SHA-256", bytes)).toString("hex");
  const downloadEvents = ["Network.requestWillBeSent", "Network.responseReceived", "Network.loadingFailed"];

  function retryAfterSeconds(headers) {
    const raw = Object.entries(headers || {}).find(([key]) => key.toLowerCase() === "retry-after")?.[1];
    if (raw === undefined) return undefined;
    const seconds = Number(raw);
    if (Number.isFinite(seconds)) return Math.max(0, seconds);
    const time = Date.parse(raw);
    if (Number.isFinite(time)) return Math.max(0, (time - Date.now()) / 1000);
  }

  function resultFailure(text, status) {
    if (status === 403 || /(?:^|\n)\s*(?:HTTP(?: Error)?\s+403\b|(?:403\s+)?Forbidden\b)|access denied/i.test(text)) {
      return "forbidden";
    }
    if (/captcha|verify you are human/i.test(text)) return "challenge";
    if ([401, 407].includes(status) || /ERR_CERT|your connection is not private/i.test(text)) return "permission";
    if (status === 429 || /(?:^|\n)\s*HTTP(?: Error)?\s+429\b|too many requests/i.test(text)) return "rate_limited";
    if ([408, 500, 502, 503, 504].includes(status) ||
        /(?:^|\n)\s*(?:HTTP(?: Error)?\s+(?:408|500|502|503|504)\b|408\s+Request Timeout\b|(?:50[0234]\s+)?(?:Internal Server Error|Bad Gateway|Service (?:Temporarily )?Unavailable|Gateway Timeout)\b)/i.test(text)) {
      return "temporary_http";
    }
    if (/ERR_(CONNECTION|TIMED_OUT|NAME_NOT_RESOLVED)|connection closed/i.test(text)) return "network";
  }

  class BrowserResult extends Error {
    constructor(code, text, page, retryAfter) {
      super(text);
      this.code = code;
      this.page = page;
      this.retryAfter = retryAfter;
    }
  }

  const own = tab => {
    ownerTabs.add(idOf(tab));
    return tab;
  };

  async function discard(tab) {
    if (!tab || !ownerTabs.has(idOf(tab)) || tab === receiver) return;
    ownerTabs.delete(idOf(tab));
    observedNetwork.delete(idOf(tab));
    await tab.close().catch(() => {});
  }

  async function readState(tab = receiver, address = receiverOrigin) {
    const current = await tab.playwright.evaluate(() => ({
      url: location.href,
      state: document.querySelector("#state")?.textContent,
      reply: document.querySelector("#reply")?.textContent,
    }));
    const url = new URL(current.url);
    if (url.origin !== address.origin || url.pathname !== address.pathname ||
        current.state === undefined || current.reply === undefined) {
      throw new Error("The exact local receipt page is unavailable");
    }
    const state = JSON.parse(current.state);
    if (tab === receiver) maxEventBytes = eventLimit(state);
    if (!["done", "blocked"].includes(state.action.kind) && state.action.reason !== "local_io" &&
        (!Number.isFinite(state.heartbeat) || Date.now() - state.heartbeat * 1000 > 20000)) {
      state.action = { kind: "waiting", reason: "receipt_worker_unavailable" };
    }
    return { state, reply: JSON.parse(current.reply) };
  }

  // Local transport is independent of the official HTTP classification and retry counters.
  class ReceiptError extends Error {
    constructor(error) {
      const text = String(error.message || error);
      const denied = /permission|denied|takeover|policy|approval|handoff/i.test(text);
      super(denied ? "Local receipt access requires permission or handoff" : "Local receipt transport failed");
      this.retryable = !denied && /timeout|timed out|ERR_|connection|target closed|tab not found|detached|local acknowledgement|not confirmed/i.test(text);
      this.original = error;
    }
  }
  async function localOperation(operation) {
    try {
      return await operation();
    } catch (error) {
      if (error instanceof BrowserResult || error instanceof ReceiptError) throw error;
      throw new ReceiptError(error);
    }
  }
  const refresh = ticket => localOperation(() => refreshLocal(ticket));
  async function refreshLocal(ticket) {
    const target = receiverUrl + (ticket ? "?ticket=" + ticket : "?status=1");
    // Only retry the local GET. Never replay a form POST or an official click on a timeout.
    for (let attempt = 0; ; attempt++) {
      try {
        if (!attempt && await receiver.playwright.evaluate(() => location.href) === target) await receiver.reload();
        else await receiver.goto(target);
        return await readState();
      } catch (error) {
        const message = String(error.message || error);
        if (attempt >= 2 || /permission|denied|takeover|policy|approval|handoff/i.test(message)) throw error;
        if (/ERR_CONNECTION_TIMED_OUT/i.test(message)) {
          await replaceReceiver(receiverUrl, true);
          return readState();
        }
        if (!/ERR_(EMPTY_RESPONSE|CONNECTION_RESET|CONNECTION_REFUSED|TIMED_OUT)|timeout|timed out/i.test(message)) throw error;
        await pause(350 * (attempt + 1));
      }
    }
  }

  async function packed(payload) {
    const source = Buffer.from(JSON.stringify(payload), "utf8");
    if (source.length > maxEventBytes) {
      throw new Error("Preserve the complete evidence: " + source.length +
        " bytes exceeds the active worker limit of " + maxEventBytes + " bytes");
    }
    if (typeof CompressionStream !== "function") return { codec: "raw", bytes: source };
    const encoded = new Blob([source]).stream().pipeThrough(new CompressionStream("gzip"));
    return { codec: "gzip", bytes: Buffer.from(await new Response(encoded).arrayBuffer()) };
  }

  let transferDeadline = Infinity;
  const finishTransfer = () => localOperation(tryTransfer);
  async function tryTransfer() {
    try {
      return await transferParts();
    } catch (error) {
      const message = String(error.message || error);
      if (!session.pending || /permission|denied|takeover|policy|approval|handoff/i.test(message) ||
          !/ERR_(CONNECTION_TIMED_OUT|EMPTY_RESPONSE|CONNECTION_RESET|TIMED_OUT)/i.test(message)) throw error;
      // A lost acknowledgement may leave an inaccessible browser-generated error page.
      // Check the same ticket on a fresh local tab before resending any transport block.
      await replaceReceiver(receiverUrl, true);
      return transferParts();
    }
  }
  async function transferParts() {
    const proof = session.pending;
    if (!proof) return (await refresh()).state;
    let { state, reply } = await refresh(proof.ticket);
    // Only page evidence may pause. A click reservation and the click belong in one step.
    const expired = () => ["menu", "list", "details"].includes(proof.kind) && Date.now() >= transferDeadline;
    const paused = () => ({ ...state, action: { kind: "waiting", reason: "evidence_transfer" } });
    if (!reply.ticket) {
      for (; proof.index < proof.parts.length; proof.index++) {
        if (expired()) return paused();
        await readState();
        const number = proof.index + 1;
        for (const [field, value] of Object.entries({
          ticket: proof.ticket, sha256: proof.sha256, part: number, total: proof.parts.length, codec: proof.codec,
        })) {
          await receiver.playwright.locator("#" + field).fill(String(value));
        }
        const textarea = receiver.playwright.locator("#data");
        await textarea.click();
        await textarea.press("Control+A");
        await receiver.clipboard.writeText(proof.parts[proof.index]);
        await textarea.press("Control+V");
        const pasted = await receiver.playwright.evaluate(() => document.querySelector("#data").value.length);
        if (pasted !== proof.parts[proof.index].length) throw new Error("The local evidence paste was incomplete");
        await receiver.playwright.getByRole("button", { name: "保存证据", exact: true }).click();
        counts.receipt_parts++;
        const expected = proof.ticket + " " + number + "/" + proof.parts.length;
        const label = receiver.playwright.locator("#ack");
        for (const delay of [0, 100, 250, 500, 1000, 2000]) {
          if (delay) await pause(delay);
          const ack = (await label.textContent() || "").trim();
          if (ack.endsWith(expected)) break;
          if (/invalid|oversized|malformed|different content/i.test(ack)) {
            session.pending = null;
            throw new Error(ack);
          }
          // The previous page's caption can remain visible briefly after a successful POST.
          if (delay === 2000) throw new Error("Awaiting the local acknowledgement for " + expected);
        }
      }
      const deadline = Date.now() + 14000;
      do {
        if (expired()) return paused();
        ({ state, reply } = await refresh(proof.ticket));
        if (reply.ticket) break;
        await pause(550);
      } while (Date.now() < deadline);
    }
    if (reply.ticket !== proof.ticket || reply.sha256 !== proof.sha256) {
      throw new Error("Workspace worker has not confirmed the queued evidence");
    }
    session.pending = null;
    if (!reply.ok) throw new BrowserResult("incomplete", reply.message);
    if (proof.detailsTab) await discard(proof.detailsTab);
    return state;
  }

  async function post(action, kind, fields, detailsTab) {
    if (session.pending) throw new Error("Resume the pending browser proof first");
    const payload = await packed({ action: action.id, kind, ...fields });
    const encoded = payload.bytes.toString("base64");
    const parts = [];
    for (let i = 0; i < encoded.length; i += partChars) parts.push(encoded.slice(i, i + partChars));
    if (!parts.length || parts.length > maxParts) {
      throw new Error("The evidence needs more than the receiver's permitted number of parts");
    }
    session.pending = { kind, detailsTab, action: action.id, parent: action.parent?.sha256, row: action.row,
                        ticket: crypto.randomUUID().replaceAll("-", ""), codec: payload.codec,
                        sha256: await hash(payload.bytes), parts, index: 0 };
    return finishTransfer();
  }

  async function readPage(tab) {
    return tab.playwright.evaluate(() => {
      const fields = {};
      for (const input of document.querySelectorAll(
        'input[name="origintype"]:not([type="radio"]), input[name="irrepcount"], input[name="kvec1"], ' +
        'input[name="nmodstar1"], input[name="irrep1"], input[name="lattparam"]')) {
        if (!input.disabled && input.value.trim() && !/^<redacted>$/i.test(input.value.trim())) {
          (fields[input.name] ||= []).push(input.value);
        }
      }
      const distortionForm = document.querySelector(
        'form:has(input[type="radio"][name="origintype"][value="completemodesdetails"])');
      const candidateHeading = distortionForm ? (document.querySelector('h1 + p')?.innerText || "") : "";
      const candidateRows = candidateHeading.split(/\r?\n/).filter(line =>
        /\bbasis\s*=/.test(line) && /\borigin\s*=/.test(line) && /\bs\s*=/.test(line) && /\bi\s*=/.test(line));
      const detailsTitle = /^ISODISTORT:\s*complete modes details$/i.test(document.title);
      const tail = detailsTitle ? Array.from(document.querySelectorAll("pre, script[src]")) : [];
      const lastPre = tail.findLastIndex(node => node.tagName === "PRE");
      const tailScripts = new Set(tail.slice(lastPre + 1).map(script => script.src.split(/[?#]/)[0].split("/").at(-1)));
      return {
        url: location.href, title: document.title, ready: document.readyState,
        text: document.body?.innerText?.slice(0, 1600) || "",
        forms: document.forms.length, pre: document.querySelectorAll("pre").length,
        detailsTitle, detailsLength: lastPre < 0 ? 0 : tail[lastPre].textContent.length,
        details: lastPre >= 0 && tail[lastPre].textContent.endsWith("\n") &&
          tailScripts.has("isodistort.js") && tailScripts.has("swingjs2.js"),
        uploadBridge: Boolean(document.querySelector('form[action="isodistortform.php"] input[name="filename"]')),
        fields,
        menu: Boolean(document.querySelector('select[name="irrep1"] option')),
        list: Boolean(document.querySelector('input[type="radio"][name="orderparam"]')),
        distortion: Boolean(distortionForm),
        distortionRow: candidateRows.length === 1 ? candidateRows[0] : null,
        search: Boolean(document.querySelector('select[name="kvec1"]')),
      };
    });
  }

  async function documentIdentity(tab) {
    const cdp = await tab.capabilities.get("cdp");
    const readTree = async () => (await cdp.send("Page.getResourceTree")).frameTree;
    let tree;
    try {
      tree = await readTree();
    } catch (error) {
      const message = String(error.message || error);
      if (/permission|access denied|policy|blocked|forbidden/i.test(message) || !/timed out|timeout/i.test(message)) {
        throw error;
      }
      await pause(350);
      tree = await readTree();
    }
    return { cdp, tree, key: tree.frame.id + ":" + tree.frame.loaderId };
  }

  async function pageMeta(tab, page, clickTime) {
    if (!official(page.url)) throw new BrowserResult("network", "The result is outside the official page");
    const { cdp, tree, key } = await documentIdentity(tab);
    if (tree.frame.url !== page.url || (page.documentKey && page.documentKey !== key)) {
      throw new BrowserResult("tab_lost", "Observed browser frame changed");
    }
    return { cdp, tree, evidence: { tab_id: idOf(tab), source_url: page.url, after: clickTime,
                                   frame_id: tree.frame.id, loader_id: tree.frame.loaderId } };
  }

  async function packet(tab, page, clickTime, mhtml = false, cache = [], rawDocument = false) {
    const { cdp, tree, evidence } = await pageMeta(tab, page, clickTime);
    const partSize = 96000;
    const readPart = (start) => tab.playwright.evaluate(([offset, size]) => {
      const html = document.documentElement.outerHTML;
      return { url: location.href, total: html.length, part: html.slice(offset, offset + size),
               doctype: document.doctype?.name || "" };
    }, [start, partSize]);
    const first = await readPart(0);
    if (!Number.isSafeInteger(first.total) || first.total < 1 || first.total > maxEventBytes) {
      throw new BrowserResult("incomplete", "The live official document exceeds the receipt size limit");
    }
    const pieces = [];
    for (let start = 0; start < first.total; start += partSize) {
      const chunk = start ? await readPart(start) : first;
      if (chunk.url !== page.url || chunk.total !== first.total || chunk.doctype !== first.doctype ||
          chunk.part.length !== Math.min(partSize, first.total - start)) {
        throw new BrowserResult("incomplete", "The live official document changed or was truncated during capture");
      }
      pieces.push(chunk.part);
    }
    if (pieces.length > 1 && (await documentIdentity(tab)).key !== tree.frame.id + ":" + tree.frame.loaderId) {
      throw new BrowserResult("tab_lost", "Browser frame changed during the segmented document capture");
    }
    const prefix = first.doctype ? "<!DOCTYPE " + first.doctype + ">\n" : "";
    const result = { ...evidence, html: prefix + pieces.join(""), fields: page.fields };
    if (rawDocument) {
      try {
        const { events } = await cdp.readEvents({
          methods: ["Network.responseReceived", "Network.loadingFinished", "Network.loadingFailed"],
        });
        const response = events.find(event => event.method === "Network.responseReceived" &&
          event.params.type === "Document" && event.params.frameId === tree.frame.id &&
          event.params.loaderId === tree.frame.loaderId && event.params.response.url === page.url);
        if (response) {
          result.http_status = response.params.response.status;
           result.retry_after_seconds = retryAfterSeconds(response.params.response.headers);
          if (events.some(event => event.method === "Network.loadingFinished" &&
            event.params.requestId === response.params.requestId)) {
            const bytes = await cdp.send("Network.getResponseBody", { requestId: response.params.requestId });
            const data = Buffer.from(bytes.body, bytes.base64Encoded ? "base64" : "utf8");
            result.document = { frame_id: tree.frame.id, loader_id: tree.frame.loaderId, url: page.url,
              request_id: response.params.requestId, base64: data.toString("base64"), sha256: await hash(data) };
          }
        }
      } catch {}
    }
    if (!mhtml) return result;
    result.mhtml = (await cdp.send("Page.captureSnapshot", { format: "mhtml" })).data;
    result.resources = [];
    const scripts = await tab.playwright.evaluate(() =>
      Array.from(document.querySelectorAll("script[src]"), script => script.src));
    for (const url of new Set(scripts)) {
      if (!(tree.resources || []).some(asset => asset.url === url)) continue;
      const bytes = await cdp.send("Page.getResourceContent", { frameId: tree.frame.id, url });
      const data = Buffer.from(bytes.content, bytes.base64Encoded ? "base64" : "utf8");
      const sha256 = await hash(data);
      result.resources.push({ url, sha256, frame_id: tree.frame.id,
        ...(cache.includes(sha256) ? {} : { base64: data.toString("base64") }) });
    }
    return result;
  }

  async function assertPage(tab, page, clickTime, role) {
    if (official(page.url) && page[role]) return;
    const visible = page.text.trim();
    const evidence = official(page.url) ? await packet(tab, page, clickTime, false, [], true).catch(() => null) : null;
    const blank = official(page.url) && !page.forms && !page.pre && /^ISODISTORT\s+SUITE\s+HELP$/i.test(visible);
    const code = resultFailure(visible, evidence?.http_status) || (blank ? "blank" : "incomplete");
    throw new BrowserResult(code, visible.slice(0, 300) || "Missing " + role + " result",
                            evidence, evidence?.retry_after_seconds);
  }

  async function formResult(tab, form, role, action) {
    const details = role === "details";
    let request = details && session.detailsRequest;
    if (request) {
      if (request.tab !== tab || request.id !== action.id || request.row !== action.row ||
          request.parent !== action.parent.sha256) {
        throw new Error("The pending details request belongs to another candidate or tab");
      }
    } else {
      request = await submitForm(tab, form, role);
      if (details) {
        Object.assign(request, { id: action.id, row: action.row, parent: action.parent.sha256 });
        session.detailsRequest = request;
      }
    }
    try {
      const result = await awaitResult(request);
      if (result && details) session.detailsRequest = null;
      return result;
    } catch (error) {
      if (details) {
        const message = String(error.message || error);
        if (!(error instanceof BrowserResult) && !/permission|denied|policy|approval|takeover|handoff/i.test(message)
            && /timeout|timed out/i.test(message) && Date.now() < request.timeout) return null;
        session.detailsRequest = null;
      }
      throw error;
    }
  }

  async function submitForm(tab, form, role) {
    if (["menu", "list", "distortion"].includes(role) && !observedNetwork.has(idOf(tab))) {
      try {
        await (await tab.capabilities.get("cdp")).send("Network.enable");
        observedNetwork.add(idOf(tab));
      } catch {}
    }
    const before = await cua.listTabs({ browser: "iab", emit: false });
    const target = await tab.playwright.locator(form).getAttribute("target");
    const previous = target === "_blank" ? null : (await documentIdentity(tab)).key;
    const at = new Date().toISOString();
    await tab.playwright.locator(form).getByRole("button", { name: "OK", exact: true }).click();
    counts.official_submissions++;
    return { tab, role, before, previous, at, nextTab: target === "_blank" ? null : tab,
      timeout: Date.now() + (role === "details" ? 120000 : 16000), length: 0 };
  }

  async function awaitResult(request) {
    const { tab, role, before, previous, at } = request;
    let nextTab = request.nextTab;
    let page;
    do {
      if (!nextTab) {
        const after = await cua.listTabs({ browser: "iab", emit: false });
        const found = after.filter(entry => !before.some(original => original.id === entry.id));
        if (found.length > 1) throw new BrowserResult("tab_lost", "More than one new result tab");
        if (found.length === 1) {
          const popup = found[0];
          if (/^(?:data|chrome-error):/i.test(popup.url || "")) {
            throw new BrowserResult("network", "The browser returned an error page before the official result");
          }
          if (official(popup.url || "about:blank")) {
            nextTab = own(await cua.getTab(String(popup.id), { browser: "iab" }));
            request.nextTab = nextTab;
          }
        }
      }
      if (nextTab) {
        page = await readPage(nextTab);
        if (role === "details" && page.detailsTitle && page.detailsLength > request.length) {
          request.length = page.detailsLength;
          request.timeout = Date.now() + 120000;
        }
        if ((page.ready === "complete" || (role === "details" && page.details)) &&
            !["about:blank", ""].includes(page.url)) {
          const identity = await documentIdentity(nextTab);
          if ((nextTab !== tab || identity.key !== previous) && (official(page.url) || page.text) &&
              !(role === "search" && page.uploadBridge && new URL(page.url).pathname === "/isodistortuploadfile.php")) {
            page.documentKey = identity.key;
            if (!(role === "details" && page.detailsTitle && !page.details)) break;
          }
        }
      }
      if (role === "details" && Date.now() >= transferDeadline && Date.now() < request.timeout) return null;
      await pause(450);
    } while (Date.now() < request.timeout);
    if (role === "details" && nextTab && page?.detailsTitle && !page.details && official(page.url)) {
      const partial = await packet(nextTab, page, at, false, [], true).catch(() => null);
      const error = new BrowserResult("incomplete", "The last mode table stopped before its required footer", partial);
      if (nextTab !== tab) error.popup = nextTab;
      throw error;
    }
    if (!nextTab || !page?.documentKey) {
      throw new BrowserResult("tab_lost", "Result tab did not settle");
    }
    try {
      await assertPage(nextTab, page, at, role);
    } catch (error) {
      if (error instanceof BrowserResult && nextTab !== tab) error.popup = nextTab;
      throw error;
    }
    return { tab: nextTab, page, at };
  }

  async function verifyParent(tab, action) {
    const observed = await tab.playwright.evaluate(() => {
      const parts = (document.body?.innerText || "").match(
        /Lattice parameters:\s*a\s*=\s*([-\d.]+),\s*b\s*=\s*([-\d.]+),\s*c\s*=\s*([-\d.]+),\s*alpha\s*=\s*([-\d.]+),\s*beta\s*=\s*([-\d.]+),\s*gamma\s*=\s*([-\d.]+)/i);
      const individual = Array.from(document.querySelectorAll('input[type="checkbox"][name^="includedisplacive"]'))
        .filter(control => /^includedisplacive\d+$/.test(control.name));
      return { cells: parts?.slice(1).map(Number) || [],
        strain: document.querySelector('input[type="checkbox"][name="includestrain"]')?.checked === true,
        displacive: !document.querySelector('input[type="checkbox"][name="includedisplacivenone"]')?.checked &&
          (document.querySelector('input[type="checkbox"][name="includedisplaciveall"]')?.checked === true ||
           (individual.length > 0 && individual.every(control => control.checked))) };
    });
    const expected = action.parent.cell.map(Number);
    return observed.strain && observed.displacive && observed.cells.length === 6 &&
      expected.every((value, i) => Math.abs(value - observed.cells[i]) <= 0.00002);
  }

  async function searchFor(action) {
    if (session.parent?.sha256 === action.parent.sha256) {
      try {
        const page = await readPage(session.parent.tab);
        if (page.search && official(page.url)) return session.parent.tab;
      } catch {}
    }
    if (observedParentTabId !== undefined) {
      const savedId = String(observedParentTabId);
      observedParentTabId = undefined;
      const saved = await cua.getTab(savedId, { browser: "iab" }).catch(() => null);
      if (saved) {
        const page = await readPage(saved).catch(() => null);
        if (page?.search && official(page.url) && await verifyParent(saved, action)) {
          session.parent = { tab: saved, sha256: action.parent.sha256 };
          return saved;
        }
      }
      throw new BrowserResult("tab_lost", "The explicitly selected parent tab could not be verified");
    }
    await discard(session.parent?.tab);
    const home = own(await cua.createBrowserTab("iab", officialHome, { visible: true }));
    const chooser = home.playwright.waitForEvent("filechooser", { timeout: 10000 });
    await home.playwright.locator('input[type="file"]').nth(0).click();
    await (await chooser).setFiles(action.parent.path);
    const form = 'form:has(input[type="hidden"][name="input"][value="uploadparentcif"])';
    const result = await formResult(home, form, "search");
    if (!await verifyParent(result.tab, action)) {
      throw new BrowserResult("invalid_query", "Uploaded parent or enabled distortion scope differs from registration",
                              await packet(result.tab, result.page, result.at));
    }
    session.parent = { tab: result.tab, sha256: action.parent.sha256 };
    if (home !== result.tab) await discard(home);
    return result.tab;
  }

  async function openMenu(action) {
    const search = await searchFor(action);
    const form = search.playwright.locator(kForm);
    const options = await search.playwright.evaluate(() => Array.from(
      document.querySelector('select[name="kvec1"]').options, option => ({ label: option.text, value: option.value })));
    const accepted = options.filter(option => compact(option.label) === compact(action.query.k_point));
    if (accepted.length !== 1) throw new BrowserResult("invalid_query", "The registered k definition is missing in the real menu");
    await form.locator('select[name="kvec1"]').selectOption(accepted[0].value);
    for (const [key, field] of Object.entries(fields)) {
      await form.locator('input[name="' + field + '"]').fill(action.query.parameters[key] || "");
    }
    await form.locator('input[name="nmodstar1"]').fill(String(action.query.nmod));
    const controls = await search.playwright.evaluate(() => {
      const select = document.querySelector('select[name="kvec1"]');
      const form = select.form;
      const value = name => form.querySelector('input[name="' + name + '"]')?.value;
      return { label: select.selectedOptions[0].text, a: value("kparam11"), b: value("kparam21"),
               g: value("kparam31"), nmod: value("nmodstar1"),
               irCount: document.querySelector('input[type="text"][name="irrepcount"]')?.value };
    });
    if (compact(controls.label) !== compact(action.query.k_point) || controls.irCount !== "1" ||
        controls.nmod !== String(action.query.nmod) ||
        Object.keys(fields).some(key => controls[key] !== (action.query.parameters[key] || ""))) {
      throw new BrowserResult("invalid_query", "The selected site controls differ from the registered parameters");
    }
    await discard(session.menu?.tab);
    const result = await formResult(search, kForm, "menu");
    if (action.menu_options) {
      const offered = await result.tab.playwright.evaluate(() => Array.from(
        document.querySelector('select[name="irrep1"]').options, option => option.value));
      if (JSON.stringify(offered.toSorted()) !== JSON.stringify(action.menu_options.toSorted())) {
        throw new BrowserResult("invalid_query", "Fresh official IR choices differ from the frozen menu",
                                await packet(result.tab, result.page, result.at));
      }
    }
    session.menu = { tab: result.tab, point: action.point };
    return result;
  }

  async function openList(action) {
    let menu = session.menu?.point === action.point ? session.menu.tab : null;
    let existing;
    if (menu) existing = await readPage(menu).catch(() => null);
    if (!existing?.menu) menu = (await openMenu(action)).tab;
    const form = menu.playwright.locator(irForm);
    await form.locator('select[name="irrep1"]').selectOption(action.option.value);
    await form.locator('input[name="irrepopd1"]').fill("");
    const chosen = await menu.playwright.evaluate(() => document.querySelector('select[name="irrep1"]').value);
    if (chosen !== action.option.value) throw new BrowserResult("invalid_query", "The actual IR selection changed");
    await discard(session.list?.tab);
    const result = await formResult(menu, irForm, "list");
    if (menu === result.tab) session.menu = null;
    session.list = { tab: result.tab, key: keyOf(action) };
    return result;
  }

  async function openCandidate(action) {
    if (session.distortion?.id === action.id) {
      const page = await readPage(session.distortion.tab).catch(() => null);
      if (page?.distortion && compact(page.distortionRow) === compact(action.row)) return session.distortion;
    }
    let list = session.list?.key === keyOf(action) ? session.list.tab : null;
    let existing;
    if (list) existing = await readPage(list).catch(() => null);
    if (!existing?.list) list = (await openList(action)).tab;
    const values = await list.playwright.evaluate(() => Array.from(
      document.querySelectorAll('input[type="radio"][name="orderparam"]'), radio => radio.value));
    const normalized = value => compact(value.replace(/^\s*\d+\s+\d+\s+\*/, ""));
    const desired = compact(action.row);
    const rows = values.map(normalized);
    const index = rows.indexOf(desired);
    if (index < 0 || rows.lastIndexOf(desired) !== index || values.length !== action.total ||
        JSON.stringify(rows.toSorted()) !== JSON.stringify(action.roster.map(compact).toSorted())) {
      throw new BrowserResult("invalid_query", "Live candidate list differs from the frozen official identity");
    }
    await list.playwright.locator('input[type="radio"][name="orderparam"]').nth(index).check();
    const checked = await list.playwright.evaluate(() => document.querySelector('input[name="orderparam"]:checked').value);
    if (normalized(checked) !== desired) throw new BrowserResult("invalid_query", "The site selected another candidate");
    await discard(session.distortion?.tab);
    const result = await formResult(list, opdForm, "distortion");
    if (compact(result.page.distortionRow) !== desired) {
      throw new BrowserResult("invalid_query", "The distortion page does not identify the selected candidate",
                              await packet(result.tab, result.page, result.at));
    }
    session.distortion = { tab: result.tab, id: action.id };
    return session.distortion;
  }

  async function pickOutput(tab, value) {
    const selector = outputForm + ' input[type="radio"][name="origintype"][value="' + value + '"]';
    await tab.playwright.locator(selector).check();
    const selected = await tab.playwright.evaluate(() => document.querySelector(
      'input[type="radio"][name="origintype"]:checked').value);
    if (selected !== value) throw new BrowserResult("invalid_query", "Another export option is active");
  }

  async function startDownload(action, tab, role) {
    await pickOutput(tab, outputs[role]);
    const live = await readPage(tab);
    if (!live.distortion || compact(live.distortionRow) !== compact(action.row)) {
      throw new BrowserResult("tab_lost", "The verified distortion changed before export");
    }
    // The local worker checks the exact BYU form and saves the HTTP response in the candidate slot.
    // Never invoke the browser's download manager, even if the worker is unavailable.
    const page = await packet(tab, live, new Date().toISOString(), false, [], true);
    const state = await post(action, "direct_export", { role, row: action.row, page });
    counts.official_submissions++;
    return state;
  }

  async function downloadResponse(intent, network) {
    if (!network) return null;
    for (let page = 0; page < 8; page++) {
      const result = await network.cdp.readEvents({ methods: downloadEvents, afterSequence: network.cursor });
      network.cursor = result.cursor;
      if (result.truncated) {
        network.gap = true;
        return null;
      }
      for (const { method, params = {} } of result.events) {
        if (method === "Network.requestWillBeSent" && params.type === "Document" &&
            params.frameId === intent.browser.frame_id && params.request?.method === "POST" &&
            (network.since === undefined || params.wallTime >= network.since) &&
            params.request.url === intent.export_url) network.requests.add(params.requestId);
        if (!network.requests.has(params.requestId)) continue;
        const response = params.response;
        if (method === "Network.responseReceived" && response?.url === intent.export_url) {
          const code = resultFailure("", response.status) || (response.status >= 400 ? "download_unresolved" : null);
          if (code) return { code, message: "Official export HTTP " + response.status,
            page: { ...intent.browser, http_status: response.status }, retry_after_seconds: retryAfterSeconds(response.headers) };
          network.responseObserved = true;
        }
        if (method === "Network.loadingFailed" && !params.canceled) {
          const code = resultFailure(params.errorText || "") || "network";
          return { code, message: params.errorText || "The browser reported a failed official export" };
        }
      }
      if (!result.hasMore) return null;
    }
    network.gap = true;
    return null;
  }

  async function inspectDownload(action, missingObservation) {
    const intent = action.intent;
    const download = { role: intent.role, after: intent.browser.after };
    // Only a pre-migration pending intent uses the old browser observation protocol.
    if (session.download?.after !== download.after && Number.isFinite(Date.parse(download.after))) {
      const tab = await cua.getTab(String(intent.browser.tab_id), { browser: "iab" }).catch(() => null);
      const frame = tab && await documentIdentity(tab).catch(() => null);
      if (frame?.key === intent.browser.frame_id + ":" + intent.browser.loader_id) {
        session.download = { after: download.after, targetsBefore: intent.targets_before,
          network: { cdp: frame.cdp, cursor: 0, requests: new Set(), since: Date.parse(download.after) / 1000 } };
      }
    }
    const probe = session.download?.after === download.after ? session.download : null;
    const fail = fields => post(action, "failure", { ...fields, download });
    const response = await downloadResponse(intent, probe?.network).catch(() => {
      if (probe?.network) probe.network.gap = true;
      return null;
    });
    if (response) return fail(response);

    const tabs = await cua.listTabs({ browser: "iab", emit: false });
    const original = tabs.find(entry => Number(entry.id) === intent.browser.tab_id);
    const before = probe?.targetsBefore || intent.targets_before;
    const results = intent.new_tab && before
      ? tabs.filter(entry => !before.includes(Number(entry.id)) &&
                    (entry.url === intent.export_url || /^chrome-error:|^data:/i.test(entry.url || ""))) : [];
    const expected = intent.new_tab ? results.length === 1 && probe && results[0] : original;
    if (expected?.url === intent.export_url) {
      const tab = await cua.getTab(expected.id, { browser: "iab" });
      const live = await readPage(tab);
      const identity = await documentIdentity(tab);
      const changed = intent.new_tab || identity.key !== intent.browser.frame_id + ":" + intent.browser.loader_id;
      if (changed && !live.distortion && live.url === intent.export_url && live.ready === "complete") {
        const page = await packet(tab, live, download.after, false, [], true).catch(() => undefined);
        const code = resultFailure(live.text, page?.http_status) || (page?.http_status >= 400 ? "download_unresolved" : null);
        if (code) {
          const state = await fail({ code, message: live.text.slice(0, 300) || "The official export reported an error",
                                     page, retry_after_seconds: page?.retry_after_seconds });
          if (intent.new_tab && state.action.kind === "waiting") await discard(own(tab));
          return state;
        }
      }
    }
    if (["ambiguous", "verify_source_inbox", "download_event_missing"].includes(intent.status)) {
      return fail({ code: "download_unresolved", message: "Verify the recorded download and its actual inbox: " + intent.status });
    }
    if (["check_browser_download", "verify_browser"].includes(intent.status)) {
      const origin = original && await cua.getTab(original.id, { browser: "iab" }).catch(() => null);
      const identity = origin && await documentIdentity(origin).catch(() => null);
      const live = identity && await readPage(origin).catch(() => null);
      if (results.length || !intent.targets_before || live?.url !== intent.browser.source_url ||
          identity?.key !== intent.browser.frame_id + ":" + intent.browser.loader_id ||
          !live?.distortion || compact(live.distortionRow) !== compact(action.row)) {
        return fail({ code: "download_unresolved", message: "Check the recorded export and its result tab before retrying" });
      }
      if (intent.status === "verify_browser") return post(action, "download_checked", { download });
      const check = missingObservation;
      if (!probe?.network?.responseObserved || probe.network.gap) {
        const age = Date.now() / 1000 - check?.observed_at;
        if (!(check?.pending === true && check.live === true && check.same_attempt === true &&
            check.missing === true && check.status === "check_browser_download" && check.action === action.id &&
            check.role === download.role && check.after === download.after && age >= 0 && age <= 20 &&
            check.new_count === 0 && check.partial_count === 0)) {
          return { action: { ...action, kind: "waiting", reason: "check_export_outcome" } };
        }
      }
      return post(action, "download_missing", { download, verified_no_download: true,
        message: "No matching pending or completed original was observed" +
          (check?.observed_at ? " at inbox check " + check.observed_at : "") });
    }
    await pause(650);
    return (await refresh()).state;
  }

  async function collectCandidate(action, deadline, missingObservation, stopAtCheckpoint) {
    const waiting = session.detailsRequest;
    if (waiting && (action.id !== waiting.id || action.row !== waiting.row ||
        action.parent.sha256 !== waiting.parent || action.details || action.intent)) {
      throw new Error("Verify the pending details request before changing candidate");
    }
    if (action.intent && action.intent.status !== "ready_to_retry") return inspectDownload(action, missingObservation);
    const distortion = waiting ? waiting.tab : (await openCandidate(action)).tab;
    let state;
    if (!action.details) {
      if (!waiting) await pickOutput(distortion, "completemodesdetails");
      const result = await formResult(distortion, outputForm, "details", action);
      if (!result) return (await refresh()).state;
      state = await post(action, "details", {
        row: action.row, page: await packet(result.tab, result.page, result.at, true, action.cached_assets),
      }, distortion !== result.tab ? result.tab : undefined);
      if (session.pending || stopAtCheckpoint) return state;
    } else {
      state = (await refresh()).state;
    }
    while (state.action.kind === "candidate" && state.action.id === action.id && Date.now() < deadline) {
      const current = state.action;
      const role = Object.keys(outputs).find(key => !current.received.includes(key));
      if (!role) break;
      if (!current.intent || current.intent.status === "ready_to_retry") {
        state = await startDownload(current, distortion, role);
      } else {
        state = await inspectDownload(current);
      }
      if (stopAtCheckpoint) break;
    }
    if (state.action.id !== action.id && !state.action.intent && !["waiting", "blocked"].includes(state.action.kind)) {
      await discard(distortion);
      session.distortion = null;
    }
    return state;
  }

  async function slice({ milliseconds = 42000, maxSteps = Infinity, missingObservation } = {}) {
    const started = Date.now();
    const deadline = started + Math.max(1000, Math.min(milliseconds, 52000));
    transferDeadline = deadline;
    const snapshot = { ...counts };
    // Resuming an existing ticket also consumes one bounded recovery step.
    const stopAtCheckpoint = Number.isFinite(maxSteps);
    let steps = session.pending && stopAtCheckpoint ? 1 : 0;
    let state = session.pending ? await finishTransfer() : (await refresh()).state;
    const startingGroups = state.groups_archived;
    while (Date.now() < deadline && steps < maxSteps) {
      const action = state.action;
      if (action.kind === "waiting" && action.retry_at && action.retry_at * 1000 < deadline) {
        await pause(Math.max(250, action.retry_at * 1000 - Date.now()));
        state = (await refresh()).state;
        continue;
      }
      if (!["menu", "list", "candidate"].includes(action.kind)) break;
      steps++;
      try {
        if (action.kind === "menu") {
          const result = await openMenu(action);
          state = await post(action, "menu", { query: action.query,
            page: await packet(result.tab, result.page, result.at, false, [], true) });
        } else if (action.kind === "list") {
          const result = await openList(action);
          state = await post(action, "list", { page: await packet(result.tab, result.page, result.at, false, [], true) });
        } else {
          const next = await collectCandidate(action, deadline, missingObservation, stopAtCheckpoint);
          missingObservation = undefined;
          state = next.action.reason === "check_export_outcome" ? { ...state, action: next.action } : next;
        }
      } catch (error) {
        if (session.pending || error instanceof ReceiptError) throw error;
        if (!(error instanceof BrowserResult)) {
          const message = String(error.message || error);
          if (/permission|approval|takeover|required handoff/i.test(message)) {
            error = new BrowserResult("permission", message);
          } else if (/timeout|connection|target closed|tab not found|detached/i.test(message)) {
            error = new BrowserResult("tab_lost", message);
          } else {
            throw error;
          }
        }
        state = (await refresh()).state;
        if (state.action.id !== action.id) return {
          action: state.action.kind, archived: state.groups_archived, reason: error.message,
          pending_download: state.action.intent?.status,
        };
        const intent = state.action.intent;
        const code = intent && ["invalid_query", "incomplete", "tab_lost"].includes(error.code)
          ? "download_unresolved" : error.code;
        state = await post(action, "failure", { code, message: error.message,
          page: error.page, retry_after_seconds: error.retryAfter,
          download: intent ? { role: intent.role, after: intent.browser.after } : undefined });
        if (state.action.kind !== "blocked") await discard(error.popup);
      }
    }
    return { action: state.action.kind, query: state.action.query?.k_point, ir: state.action.option?.ir,
      candidate: state.action.number, pending_download: state.action.intent?.status,
      check_export: state.action.reason === "check_export_outcome" ? {
        action: state.action.id, role: state.action.intent.role, after: state.action.intent.browser.after,
      } : undefined,
      next_part: session.pending && session.pending.index < session.pending.parts.length
        ? session.pending.index + 1 : undefined,
      total_parts: session.pending?.parts.length, pending_ticket: session.pending?.ticket,
      archived: state.groups_archived, added: state.groups_archived - startingGroups,
      points_complete: state.points_complete, points_total: state.points_total,
      last_event: state.last_event, retry_at: state.action.retry_at,
      reason: state.action.reason || (session.detailsRequest ? "details_loading" : undefined),
      elapsed_ms: Date.now() - started, steps, official_submissions: counts.official_submissions - snapshot.official_submissions,
      receipt_parts: counts.receipt_parts - snapshot.receipt_parts };
  }

  // A host tool timeout can leave its asynchronous slice running. Join that slice.
  let active = null;
  function exclusive(kind, operation) {
    if (active) {
      if (kind === "run" && active.kind === kind) return active.promise;
      return Promise.reject(new Error("The browser driver is busy: " + active.kind));
    }
    const promise = Promise.resolve().then(operation).finally(() => { active = null; });
    active = { kind, promise };
    return promise;
  }
  const run = options => exclusive("run", async () => {
    try {
      return await slice(options);
    } catch (error) {
      if (!(error instanceof ReceiptError)) throw error;
      if (!error.retryable) throw error.original;
      return { action: "waiting", reason: "receipt_transport", pending_ticket: session.pending?.ticket,
        confirmed_parts: session.pending?.index, total_parts: session.pending?.parts.length };
    }
  });
  const status = () => exclusive("status", async () => (await refresh()).state);
  async function replaceReceiver(url, leaveErrorTab = false) {
    const address = receiptAddress(url);
    const proof = session.pending;
    const view = url + (proof ? "?ticket=" + proof.ticket : "?status=1");
    const next = await cua.createBrowserTab("iab", view, { visible: false });
    let state;
    try {
      const result = await readState(next, address);
      state = result.state;
      eventLimit(state);
      if (!Number.isFinite(state.heartbeat) || Math.abs(Date.now() - state.heartbeat * 1000) > 20000) {
        throw new Error("The replacement receiver has no live heartbeat");
      }
      if (proof && (result.reply.ticket
          ? result.reply.ticket !== proof.ticket || result.reply.sha256 !== proof.sha256
          : state.action.id !== proof.action || state.action.parent?.sha256 !== proof.parent ||
            state.action.row !== proof.row)) {
        throw new Error("The replacement receiver does not match the pending browser evidence");
      }
    } catch (error) {
      await next.close().catch(() => {});
      throw error;
    }
    const prior = receiver;
    receiver = next;
    maxEventBytes = eventLimit(state);
    receiverUrl = url;
    receiverOrigin = address;
    if (!leaveErrorTab) await prior.close().catch(() => {});
    return { action: state.action.kind, id: state.action.id, pending: proof?.ticket };
  }
  const reconnect = url => exclusive("reconnect", () => replaceReceiver(url));
  const close = () => exclusive("close", async () => {
    if (session.pending || session.detailsRequest) throw new Error("Resume the pending evidence before closing the driver");
    for (const id of [...ownerTabs]) {
      await discard(await cua.getTab(String(id), { browser: "iab" }).catch(() => null));
    }
    await receiver.close();
  });

  return { run, status, reconnect, close };
};
