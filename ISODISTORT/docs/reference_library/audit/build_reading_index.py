"""Build the local research catalogue from the bibliographic and search records."""
from __future__ import annotations

import csv
import hashlib
from html import escape
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import quote

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "audit"
SCOPES = {"direct": "直接相关", "adjacent": "相关研究", "monograph": "专著",
          "other": "其他记录", "meeting_or_short_record": "会议或短记录", "duplicate": "重复记录"}
STATUSES = {"meeting_abstract_checked": "会议摘要整页已读",
            "complete_online_text_checked": "在线逐页读完，缺本地 PDF",
            "complete_local_text_checked": "本地版本逐页读完",
            "incomplete_scan_checked": "扫描件缺页", "archived_only": "仅存档",
            "link_only_unavailable": "链接存目"}
HEAD = ["文献键", "检索编号", "分类", "核读状态", "年份", "题名", "作者", "刊物及页码",
        "DOI", "本地文件", "PDF页数", "SHA-256", "引文位置", "核读笔记", "来源", "馆藏说明"]


def read(p):
    return json.loads(p.read_text(encoding="utf8"))


def pdf_info(path, digest):
    assert path.is_file() and path.resolve().is_relative_to(ROOT / "pdf"), path
    raw = path.read_bytes()
    assert raw.startswith(b"%PDF-") and hashlib.sha256(raw).hexdigest() == digest, path
    info = subprocess.check_output(["pdfinfo", str(path)])
    return int(re.search(rb"Pages:\s+(\d+)", info)[1])


def rows():
    ledger = read(AUDIT / "paper_search_20261218.json")
    search = ledger["records"]
    assert len({r["key"] for r in search}) == len(search)
    refs = {r["id"]:r for r in read(ROOT / "sources.json")["sources"]}
    acquired = {r["id"]:r for r in read(AUDIT / "download_manifest.json")}
    used = {}
    for n, f in enumerate(("isodistort_theoretical_foundations", "unsupported_algorithm_proofs",
                           "crystal_distortion_completeness"), 1):
        tex = (ROOT / "latex" / (f + ".tex")).read_text(encoding="utf8")
        for group in re.findall(r"\\cite\w*(?:\[[^]]*\])?\{([^}]+)\}", tex):
            for item in group.split(","):
                used.setdefault(item.strip(), set()).add(str(n))
    by_key = {x["key"]:x for x in search}
    assert set(used) <= set(refs)
    found = set()
    for ident, r in refs.items():
        f = ROOT / r["local_file"]
        short = r.get("search_key", "")
        kind = SCOPES.get(r.get("scope"), "补充材料" if f.suffix == ".pdf" or r.get("journal") else "其他来源")
        if short:
            assert by_key[short]["source_id"] == ident
        names = ", ".join(r.get("authors") or [r.get("corporate_author", "")])
        journal = " · ".join(str(r[k]) for k in ("journal","booktitle","series","volume","pages") if r.get(k))
        cited = "、".join(sorted(used.get(ident, set())))
        memo = r["annotation"]["reviewed_material"]
        status = STATUSES.get(r.get("review_status"), "部分核读" if r.get("journal") or f.suffix == ".pdf" else "出处记录")
        holding = by_key.get(short, {}).get("holding", ledger.get("additional_holdings", {}).get(ident, ""))
        if f.suffix == ".pdf" and f.is_file():
            digest = acquired[ident]["sha256"]
            pages = pdf_info(f, digest)
            assert pages == r.get("archived_pages", pages), ident
            local = r["local_file"]
            found.add(local)
        else:
            local = pages = digest = ""
        yield [ident, short, kind, status, r.get("year") or "", r["title"], names, journal,
               r.get("doi",""), local, pages, digest, cited, memo, r["url"], holding]
        for v in r.get("other_versions", []):
            pages = pdf_info(ROOT / v["file"], v["sha256"])
            found.add(v["file"])
            yield [ident + "-" + v.get("suffix", "ms"), "", "补充材料", v.get("status","版本核对"), r.get("year") or "",
                   r["title"] + "（" + v.get("label", "手稿") + "）", names, "", r.get("doi",""), v["file"], pages,
                   v["sha256"], "", v["note"], v.get("url", r.get("doi_url","")), ""]
    assert found == {x.relative_to(ROOT).as_posix() for x in (ROOT/"pdf").glob("*.pdf")}
    for x in search:
        if "source_id" in x:
            assert x["source_id"] in refs
            continue
        status = "未取得全文" if x["scope"] in {"direct","adjacent"} else "检索记录"
        yield ["", x["key"], SCOPES[x["scope"]], status, x.get("year",""), x["title"],
               x.get("names",""), x.get("cite",""), x.get("doi",""), "", "", "", "",
               "", x.get("link",""), x.get("holding","")]


def h(v):
    return escape(str(v), quote=True)


def link(url, label):
    return f'<a href="{h(url)}">{h(label)}</a>'


def build():
    data = sorted(rows(), key=lambda x:(not x[9], not x[12], x[2] != "直接相关", str(x[4]), x[5]))
    with (ROOT / "文献索引.csv").open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(HEAD)
        for row in data:
            w.writerow([("'" + str(v)) if str(v).startswith(("=", "+", "-", "@")) else v for v in row])
    files = [r for r in data if r[9]]
    complete = [r for r in files if r[3] == STATUSES["complete_local_text_checked"]]
    checked = [r for r in complete if r[1]]
    missing = sum(r[2] == "直接相关" and not r[9] for r in data)
    online = sum(r[3] == STATUSES["complete_online_text_checked"] for r in data)
    abstracts = sum(r[3] == STATUSES["meeting_abstract_checked"] for r in data)
    count = sum(bool(r[12]) for r in data)
    search = read(AUDIT / "paper_search_20261218.json")
    sz = search.get("cuhksz", {}).get("queries", {})
    hk = {x["key"]: x.get("holding_status") for x in search["records"]}
    out = ["""<!doctype html><html lang="zh-Hans"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>晶体畸变文献库 · CRIS</title>
<style>
*{box-sizing:border-box}body{margin:0 auto;padding:2.4em 5% 6em;max-width:1100px;background:#f5f7f7;color:#1a3042;font:16px/1.6 system-ui,"Microsoft YaHei",sans-serif}
h1{font-size:clamp(28px,4vw,41px);margin:.16em 0;line-height:1.25}a{color:#006660;text-underline-offset:3px}small,summary{color:#475f70}
nav{position:sticky;top:0;padding:12px 0;background:#f5f7f7;border-bottom:1px solid #94abae;display:flex;gap:.5em;flex-wrap:wrap;align-items:center}
input,select,button{padding:.57em;border-radius:5px;border:1px solid #9ab2b8;color:#163345;background:white;font:inherit;max-width:100%}
input{width:22em;flex:2 1 16em}button,summary{cursor:pointer}article{padding:1.25em .25em;border-bottom:1px solid #d6e0e0;overflow-wrap:anywhere}
h2{font-size:1.16em;line-height:1.36;margin:.38em 0}p{margin:.28em 0}strong{color:#0c675f}em{color:#9c441c;font-style:normal}
code{font-size:.85em}summary{margin-top:.4em}.notice{margin:.95em 0;padding:.9em 1em;border-left:3px solid #c98435;background:#fff8ec}
@media print{nav{display:none}article{break-inside:avoid}}@media(max-width:620px){nav{position:static}}
</style><body><header><strong>CRIS　/　ISODISTORT　　·　　2026 年 12 月 18 日</strong>
<h1>晶体畸变文献库</h1>""",
           f"<p>本地 {len(files)} 份 PDF，逐页读完 {len(complete)} 份本地版本，共 {sum(r[10] for r in complete)} 页。其中三位作者清单内 {len(checked)} 份，共 {sum(r[10] for r in checked)} 页。另有 {online} 项仅在线通读、{abstracts} 份会议摘要整页核读。三篇证明实引 {count} 项来源。包含重印封面、附录与勘误。</p>",
           f'<div class="notice">同一论文的旧扫描和手稿另列。直接相关清单有 {missing} 条缺本地 PDF。在线读完与本地存档分别标记。两馆入口供复查，显示可获取不保证能下载。馆藏副本仅供个人研究。题名筛选存在遗漏可能。作者稿、预印本与期刊排版页码可能不同。三篇证明以 1、2、3 标记。</div>',
           link("文献索引.csv","下载完整索引 CSV"),
           """</header><nav><input id="q" type="search" aria-label="检索" placeholder="作者、DOI、题名、编号或中文笔记">
<select id="view" aria-label="状态"><option value="file">本地 PDF 与扫描件</option><option value="read">逐页读完（含在线）</option><option value="abstract">会议摘要整页已读</option>
<option value="gap">直接相关缺本地全文与缺页</option><option value="pending">待补本地全文或核读（含相关研究与实引）</option>
<option value="hk">待补 · 香港馆电子题录命中</option><option value="sz">待补 · 深圳馆显示全文或 PDF 入口</option>
<option value="szpdf">待补 · 深圳馆显示 Get PDF</option>
<option value="cited">三篇证明引用</option>
<option value="all">全部检索记录</option></select>
<select id="who" aria-label="作者"><option value="">所有作者</option><option>Stokes</option><option>Campbell</option><option>Hatch</option></select>
<button id="reset">重置</button><span id="total" aria-live="polite"></span></nav><main>"""]
    for ident,key,scope,state,year,title,names,journal,doi,local,pages,digest,cited,memo,src,holding in data:
        filters = ["all"]
        if local: filters.append("file")
        if state in {STATUSES["complete_local_text_checked"], STATUSES["complete_online_text_checked"]}:
            filters.append("read")
        if state == STATUSES["meeting_abstract_checked"]: filters.append("abstract")
        if cited: filters.append("cited")
        if scope == "直接相关" and (not local or state == "扫描件缺页"): filters.append("gap")
        if state in {"未取得全文", "扫描件缺页", STATUSES["complete_online_text_checked"]} or (cited and state == "部分核读"):
            filters.append("pending")
            if hk.get(key) == "catalogue_match": filters.append("hk")
            signal = sz.get(key or ident, {}).get("signal")
            if signal in {"P", "Y"}: filters.append("sz")
            if signal == "P": filters.append("szpdf")
        status = "em" if "pending" in filters else "strong"
        text = link(local,title) if local else h(title)
        tag = " · ".join(h(x) for x in (key,ident,year,scope,("证明 "+cited if cited else "")) if x)
        out.append(f'<article data-kind="{" ".join(filters)}" data-names="{h(names.lower())}"><small>{tag}</small>　<{status}>{h(state)}</{status}><h2>{text}</h2><p>{h(names)}</p><small>{h(journal)}</small>')
        if memo: out.append("<p>"+h(memo)+"</p>")
        if holding: out.append("<p>"+h(holding)+"</p>")
        urls = []
        if local: urls.append(link(local,f"打开 PDF · {pages} 页"))
        if doi: urls.append(link("https://doi.org/"+quote(doi,safe="/().:-_"),doi))
        if src.startswith(("https://","http://")) and not src.lower().startswith("https://doi.org/"):
            urls.append(link(src,"出处"))
        if doi or key:
            query = quote(str(doi or title), safe="").replace("%2F", "~2F")
            urls.append(link("https://julac-cuhk.primo.exlibrisgroup.com/discovery/search?query=any,contains,"
                             +query+"&tab=default_tab&search_scope=All&vid=852JULAC_CUHK:CUHK&lang=en&offset=0",
                             "CUHK 香港馆"))
            term = sz.get(key or ident, {}).get("query") or doi or f'"{title}"'
            urls.append(link("https://cuhksz.primo.exlibrisgroup.com.cn/nde/search?query="
                             +quote(term, safe="")+"&tab=Everything&search_scope=MyInst_and_CI"
                             "&pcAvailability=true&lang=en&vid=86CUHKSZ_INST:86CUHKSZ",
                             "CUHKSZ 深圳馆"))
        if urls: out.append("<p>"+"　".join(urls)+"</p>")
        if local: out.append("<details><summary>文件与校验值</summary><code>"+h(Path(local).name)+"　SHA-256　"+digest+"</code></details>")
        out.append("</article>")
    out.append("""</main><script>
const by=id=>document.getElementById(id), list=[...document.querySelectorAll('article')].map(a=>[a,a.textContent.toLowerCase()]);
function filterRows(){let n=0; const tokens=by('q').value.trim().toLowerCase().split(/\\s+/);
for(const [el,text] of list){el.hidden=!(el.dataset.kind.split(' ').includes(by('view').value)&&el.dataset.names.includes(by('who').value.toLowerCase())&&tokens.every(t=>text.includes(t))); if(!el.hidden)n++}
by('total').textContent=n+' 条'}
for(const k of ['q','view','who'])by(k).addEventListener('input',filterRows);
by('reset').onclick=()=>{by('q').value=by('who').value='';by('view').value='file';filterRows()};filterRows();
</script></body></html>""")
    (ROOT / "文献索引.html").write_text("\n".join(out),encoding="utf8")
    print(f"{len(files)} PDFs, {len(data)} entries, {len(checked)} author texts read, {count} citations")


if __name__ == "__main__":
    build()
