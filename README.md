# ISODISTORT 官网采集工具

在 Codex 内置浏览器 `@Browser` 中核对 BYU ISODISTORT 页面和候选，由本地工作区接收 CIF、IsoVIZ、TOPAS 和完整模式详情。
本机根目录为 `E:\CRIS_download`。与 `E:\CRIS`、`E:\CRIS_REA` 平行放置即可。命令均在本目录执行。
使用 Python 3.11 以上及 requests、lxml。已部署 CRIS 时可使用 `..\CRIS\.venv\Scripts\python.exe`。

采集运行期间，主智能体每 5 分钟在当前 Codex 会话发送进度简报。模型分工、恢复和采集步骤见
[浏览器工作流](docs/AGENT_CAPTURE_WORKFLOW.md)。

Method 2 三维单 IR 自动采集中，浏览器传回已核对的畸变页。收件器校验候选行、k 点、IR、导出角色和 BYU 表单地址，
用同一个官方表单提交 HTTP POST。响应首次写入 `.capture_runs/<会话>/<运行>/downloads/cNNN-attempt-01/response-<编号>/`。
校验原始响应和凭据后，在同一候选目录内原子改名为标准文件名。表单、元数据与详情页证据保留在本机。
浏览器不会发起这三个文件的默认下载。旧版仅浏览器保存的收据和新 `browser_form_http` 收据分别识别。
达到四件套及配套资源的发布要求后才写入 `official_output/`。单点闭合后核对该点正式归档。
旧会话通过只读路径映射识别迁移前的记录。原始收据保持原字节，系统下载目录不参与接收、恢复或清理。
单份网页证据完整解码后上限为 128 MiB，实际限制由运行中的收件器给出。超限时保留原页和完整载荷，
暂停该次提交，按工作流检查收件器版本和状态。
[启动与续采](docs/AGENT_CAPTURE_WORKFLOW.md#method-2-自动续采)

## 本机存档点

Git 分支 `codex/cris-download` 仅包含采集工具、测试、规则与说明。完成一轮采集并停止写入后，在本目录执行以下命令。
首次创建会输出 SHA-256，应单独记录该值。复查时可追加 `--sha256 <首次摘要>` 来验证基准本身。

```powershell
Set-Location -LiteralPath 'E:\CRIS_download'
& ..\CRIS\.venv\Scripts\python.exe -B -X utf8 archive_checkpoint.py create review-001
& ..\CRIS\.venv\Scripts\python.exe -B -X utf8 archive_checkpoint.py verify review-001
```

`.archive_checkpoints/` 只在本机保存相对路径、大小、SHA-256 和分区汇总。覆盖正式结果、原始采集、输入、网页、历史和实验档案。
检查发现缺失、变化或新增时退出码为 1。创建另一存档点使用新名字，原基准不能覆盖。存档点只能检测差异，恢复仍需要原件或备份。

## 开始采集

在本目录运行以下命令开始 Method 1 实验。

```powershell
python capture.py start --parent 'experiment_data/EuAl4 Parent.cif' --method 1 --run-id eual4-smoke
```

目前的原始母相是 `4310_tetra.cif`、`NdNiO2 own.cif`、`EuAl4 Parent.cif`。
另一个晶体可以直接传入新原始 CIF 的绝对路径。脚本记录文件名、路径和 SHA-256，
浏览器操作员按该记录重新打开上传页面，选择对应文件并核对官网母相信息。

实验运行可以用 `--session` 将同一轮的多种 Method 放在一起。正式采集启动后使用
`--track official`。四种 Method 都可准备三维四件套归档，按各自的证据合同验收。
Method 2 使用 `--query` 传入已经确认的 k 点定义、独立参数、`nmod` 及选定 IR。下面是一份
`query.json` 示例。

```json
{
  "k_folder": "LD_g1-6",
  "k_point": "LD, k10 (0,0,g)",
  "parameters": {"g": "1/6"},
  "nmod": 0,
  "ir": "LD1"
}
```

Method 3 的查询 JSON 包含 `case_folder`、`basis`、`lattice`（`direct` 或 `reciprocal`）、
`space_group` 或 `point_group`，以及实际选择的 `centering`。Method 4 的查询 JSON 包含
`case_folder`、`basis`、`origin`（`auto` 或三个有理数）和 `matching`（`nearest` 或 `robust`）。
`robust` 时也登记正数 `threshold_angstrom`。勾选 Map atoms manually 的流程保留实验记录。
独立女儿相由 `--daughter` 指定。Method 3、4 的 `basis` 使用三行有理数矩阵。Method 4 的正式核对
要求输入 CIF 有明确的空间群编号及原子位点表，两份浏览器页面可在同一 setting 识别母相和女儿相的
位点。四件套幅值核对采用默认导出列。
对含多个结构的原始 CIF，通过 `--parent-block` 或 `--daughter-block` 明确选块，使用命令返回的
`upload_paths`。运行记录保存完整源文件和实际上传数据块的指纹。
官网到官网的 Method 4 回传实验使用 `--daughter-from-capture <来源候选的收件 JSON>`。指定与来源一致的
`--session` 和母相。脚本核对同批 Method 1–3 的三维已验证候选、浏览器收件指纹及至少一个非零的
位移或应变幅值，然后返回原下载文件的上传路径。正式采集和 CRIS 计算继续使用独立输入规则。
正 `nmod` 的完整查询经逐条核验与用户批准后可移交正式超空间档案，按官网提供的导出与配套资源验收。
三维四件套验收适用于三维查询。叠加 IR 的响应和可用导出保存在实验暂存。
具体提交与另存操作见 [浏览器工作流](docs/AGENT_CAPTURE_WORKFLOW.md)。

## 内置浏览器批次收件

三维 Method 1–3 的实验和正式运行都可在冻结候选索引后使用本机批次脚本。索引登记官网候选清单的
相对路径、官网来源、SHA-256 和有序候选行。明确指定首尾候选，在内置浏览器打开脚本输出的本机确认页。

```powershell
python edge_batch.py --run '实验采集存档/<会话>/method1' --first 1 --last 2 --browser-file-receipts
```

`--browser-file-receipts` 使用实际官网标签 ID、网址、操作前的带时区时间和落盘文件作为收件证据。
浏览器标准下载事件给出登记目录中的实际路径时，可同时登记该路径。仅凭本地文件收件时，收件器核对
唯一新增的对应文件及其创建时间。完整模式详情及配套资源保存到确认页显示的位置，登记实际保存前的时间。
脚本核验四件套并归档，然后显示下一候选。发生异常时保留当前候选，按确认页问题修复并复测。
Method 1、2 正式浏览器归档还核对详情正文结束与随后出现的两份官网脚本，脚本须保存在该页配套目录。
用实际会话名替换示例里的占位。正式运行的 `--run` 指向 `.capture_runs/<会话>/<运行>`，四件套
通过原有归档校验后写入 `official_output/`。Method 1 使用 `--checkpoint` 续跑时会核对断点，已有
待确认 TOPAS 时继续核对时间和指纹。确认页显示每个候选的实际下载槽，使用浏览器另存到这里。
`--inbox` 仅用于明确指定的项目内暂存目录，禁止指向系统下载目录、工作区外部、原始输入或档案区。

## 单项收件与归档

在运行目录下先创建目标槽并直接另存，保持文件名不变。无法选择位置时暂停该项，避免下载到系统目录。
`receive` 默认在目标槽原位验证时间、文件身份和哈希。仅当为旧批次明确指定独立的项目内 `--inbox` 时，
才使用同卷移交或 `--keep-source` 保留副本。

```powershell
New-Item -ItemType Directory -Force -Path '实验采集存档/eual4-smoke/downloads/candidate-01'
$clickedAfter = (Get-Date).ToString('o')
# 在内置浏览器直接另存到刚创建的目录，再登记此次收件。
python capture.py receive --run '实验采集存档/eual4-smoke' --slot candidate-01 `
  --browser-name subgroup.cif --after $clickedAfter
```

将官网候选页和所有实际下载件放在该运行目录内。`receipt.json` 记录可见来源和每件文件的
实际路径，文件路径相对于运行目录。`candidate_row` 保留看到的完整行。下面是 Method 1 的
收件结构示例。

```json
{
  "source_url": "https://landau3.byu.edu/isodistortform.php",
  "uploaded_parent": "EuAl4 Parent.cif",
  "candidate_row": "从实际结果网页记录的完整一行",
  "result_page": "downloads/official-candidates.html",
  "files": {
    "cif": "downloads/candidate-01/subgroup.cif",
    "isoviz": "downloads/export.isoviz",
    "topas": "downloads/TOPAS.STR",
    "details": "downloads/ISODISTORT_ complete modes details.html"
  }
}
```

保存 Complete modes details 时使用 **网页，完整** 并保留同名 `_files` 目录，再运行归档命令。
归档核对 HTML 直接嵌入的本地资源，要求这些文件留在本页的配套目录。
Method 3 的 `result_page` 使用 `ISODISTORT_ distorted structure_ subgroup.html`。Method 4
用 `ISODISTORT_ distortion.html` 作 `result_page`，另在收件里用 `basis_page` 指向完整保存的
`ISODISTORT_ distorted structure (basis).html`，并在提交前开始记录 `submitted_query` 所需的
实际基、原点和匹配参数。归档收据同时记录冻结输入、查询、收件与各件文件的 SHA-256。

```powershell
python capture.py archive --run '实验采集存档/eual4-smoke' --receipt '实验采集存档/eual4-smoke/receipt.json'
```

- `实验采集存档/<运行>/` 保留浏览器实测的原件、记录和 `verified/` 中核对过的四件套。
- `.capture_runs/<运行>/` 保存正式采集的暂存原件、候选页和校验收据。实验结果获批移交时，
  在此保留原清单和原始收据，并用移交清单登记去向及 SHA-256。
- `output_compare/` 只读保存此前的官网导出。
- `official_output/<母相文件名>/官网/MethodN/` 保存新正式结果。Method 1 使用 `<IR>_<OPD>_SG<号>/`。
  Method 2 使用 `<K>/nmod0/<IR>_<OPD>/`。Method 3 使用 `<case>/C<结果行序号>_SG<号>/`，查询列表放在
  `<case>/`。Method 4 使用 `<case>/`，其中保留基选择页、distortion 页和上传的 `daughter.cif`，
  后者作为输入证据。四件套沿用 `subgroup.cif`、`data.isoviz`、`topas.str` 和
  `ISODISTORT_ complete modes details.html`。
- 已核验的超空间结果放在
  `official_output/<母相文件名>/官网/超空间/Method2/<K>/nmod<N>/<IR>_<OPD>_SSG<超空间群号>/`。
  目录名中的 `C%2A` 表示官网标签 `C*`。移交收据保留原标签和完整候选行。三维对照沿用
  `官网/Method2/` 作为读取根。

目标候选目录已存在时，只在文件逐一同哈希的情况下补写本次收据，原档始终保留。若四件套缺项，
继续在同一官网候选获取缺项，再用原运行的浏览器记录核对。Method 1/2 的正式列表页登记沿用
[网页存档规则](webpage_info/README.md)。CRIS 本地计算结果保存在 CRIS 的本地产物目录。

本工具校验浏览器收件的文件角色、候选身份、资源路径和 SHA-256。晶体学数值对照由
CRIS 的独立验证工作流完成。

## 经授权的官网表单脚本

已授权采用程序化采集的批次可用 `capture_http.py` 在登记的范围内提交 Method 1 和三维单 IR
Method 2 表单。此入口需要 `requests` 和 `lxml`。每次提交沿用当次官网页面的表单，原始响应、下载文件、网页资源、
SHA-256 和正式归档收据保存在本轮的 `.capture_runs/`。正式候选目录由 `capture.py` 校验及发布。

```powershell
python capture_http.py --scope '.capture_runs/<会话>/采集范围.json' --mother 'EuAl4 Parent.cif' --only-k SM
```

`--only-k` 可重复以核对已选定的 k 点。正式运行遇到 HTTP 403 或 429 时保留响应并结束当前脚本请求。
`--request-interval` 可加长两次官网请求之间的最短间隔，单位为秒。
同一会话的正式采集入口共用会话锁。已建立 IAB 断点的 Method 2 队列从原 IAB 断点续采。
从本轮已采的浏览器 Method 1 批次续采时，可通过 `--continue-edge-method1` 指定该批次目录。
脚本核对母相、当次官网全部候选、原收据和正式文件的 SHA-256，再从未采候选继续。
如实记录未取得的候选，需要现场核对时使用 Codex 内置浏览器。脚本来源收据与浏览器下载收据各自保留原始证据。
