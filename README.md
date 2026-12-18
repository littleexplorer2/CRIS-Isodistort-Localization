# ISODISTORT 官网采集工具

通过 Codex 内置浏览器 `@Browser`（`iab`）核对 BYU ISODISTORT 页面与候选，在本地工作区接收并校验 CIF、IsoVIZ、TOPAS 及完整模式详情四件套。根目录为 `E:\CRIS_download`（与 `E:\CRIS`、`E:\CRIS_REA` 平行），需 Python 3.11+、`requests`、`lxml`（可直接使用 `..\CRIS\.venv\Scripts\python.exe`）。

智能体分工、5 分钟简报、异常恢复与完整操作步骤见 [浏览器工作流](docs/AGENT_CAPTURE_WORKFLOW.md)。

## 1. Method 2 自动直收机制

三维单 IR 自动采集由浏览器传回已核对的畸变页，收件器核验候选行、k 点、IR、导出角色与 BYU 表单地址后，直接向同一官方表单提交 HTTP POST：
- 响应首次落盘于 `.capture_runs/<会话>/<运行>/downloads/cNNN-attempt-01/response-<编号>/`，校验后在候选目录内原子改名为标准文件名，四件套及配套资源齐备后发布至 `official_output/`。
- 原始收据与详情页证据保留原字节；系统下载目录不参与接收、恢复或清理。
- 单份网页证据完整解码上限默认 128 MiB（以运行中收件器公布值为准）；超限时保留原页和完整载荷并暂停提交。

## 2. 本机存档点（`archive_checkpoint.py`）

Git 分支 `codex/cris-download` 仅跟踪工具、测试、规则与说明。每轮采集停止写入后创建/核验本机指纹基准（存于 `.archive_checkpoints/`，新基准须用新名，不可覆盖旧基准；发现差异退出码为 1）：

```powershell
Set-Location -LiteralPath 'E:\CRIS_download'
& ..\CRIS\.venv\Scripts\python.exe -B -X utf8 archive_checkpoint.py create review-001
& ..\CRIS\.venv\Scripts\python.exe -B -X utf8 archive_checkpoint.py verify review-001 --sha256 <首次摘要>
```

## 3. 启动采集与查询格式

```powershell
python capture.py start --parent 'experiment_data/EuAl4 Parent.cif' --method 1 --run-id eual4-smoke
```

- 现有原始母相：`4310_tetra.cif`、`NdNiO2 own.cif`、`EuAl4 Parent.cif`（新晶体传绝对路径）；多结构 CIF 用 `--parent-block` / `--daughter-block` 选块并按返回的 `upload_paths` 上传。
- 多 Method 共用 `--session`，正式采集加 `--track official`。
- **Method 2**（`--query query.json`）：指定 `k_folder`、`k_point`、`parameters`、`nmod`、`ir`（示例：`{"k_folder":"LD_g1-6","k_point":"LD, k10 (0,0,g)","parameters":{"g":"1/6"},"nmod":0,"ir":"LD1"}`）。正 `nmod` 经核验与批准后移交正式超空间档案；叠加 IR 留在实验暂存。
- **Method 3**：`case_folder`、`basis`（3 行有理矩阵）、`lattice`（`direct`/`reciprocal`）、`space_group` 或 `point_group`、`centering`。
- **Method 4**：`--daughter` 指定独立女儿相；查询 JSON 含 `case_folder`、`basis`、`origin`（`auto` 或 3 个有理数）、`matching`（`nearest`/`robust`，`robust` 另加正数 `threshold_angstrom`）。官网回传实验可用 `--daughter-from-capture <来源收件 JSON>`（核对同批已验证三维候选与非零幅值；正式采集与 CRIS 计算仍守独立输入规则）。

## 4. 批次收件、单项归档与目录合同

### 批次收件（三维 Method 1–3）

```powershell
python edge_batch.py --run '实验采集存档/<会话>/method1' --first 1 --last 2 --browser-file-receipts
```

正式运行 `--run` 指向 `.capture_runs/<会话>/<运行>`；Method 1 续跑用 `--checkpoint`。`--inbox` 仅限显式指定的项目内暂存目录，严禁指向系统下载目录或档案区。

### 单项收件与归档

```powershell
New-Item -ItemType Directory -Force -Path '实验采集存档/eual4-smoke/downloads/candidate-01'
$clickedAfter = (Get-Date).ToString('o')
# 在内置浏览器直接另存至目标槽后登记收件：
python capture.py receive --run '实验采集存档/eual4-smoke' --slot candidate-01 --browser-name subgroup.cif --after $clickedAfter
python capture.py archive --run '实验采集存档/eual4-smoke' --receipt '实验采集存档/eual4-smoke/receipt.json'
```

`receipt.json` 记录 `source_url`、`uploaded_parent`、`candidate_row`、`result_page`（Method 3 用 `ISODISTORT_ distorted structure_ subgroup.html`；Method 4 用 `ISODISTORT_ distortion.html` 并附 `basis_page` 与 `submitted_query`）及 `files`（`cif`/`isoviz`/`topas`/`details` 相对路径）。保存完整模式详情时须选**网页，完整**并保留同名 `_files` 目录。

### 正式归档路径与规则

- `实验采集存档/<运行>/`：浏览器实测原件与 `verified/` 核对四件套；`.capture_runs/<运行>/`：正式采集暂存原件与收据；`output_compare/`：只读历史导出。
- `official_output/<母相文件名>/官网/`：
  - Method 1：`Method1/<IR>_<OPD>_SG<号>/`
  - Method 2：`Method2/<K>/nmod0/<IR>_<OPD>/`
  - Method 3：`Method3/<case>/C<序号>_SG<号>/`（列表存 `<case>/`）
  - Method 4：`Method4/<case>/`（含基选择页、distortion 页与上传的 `daughter.cif`）
  - 超空间：`超空间/Method2/<K>/nmod<N>/<IR>_<OPD>_SSG<号>/`（`C%2A` 表示 `C*`）
- 四件套标准文件名：`subgroup.cif`、`data.isoviz`、`topas.str`、`ISODISTORT_ complete modes details.html`。目标已存在时仅在逐文件同哈希时补写收据，绝不覆盖原档；缺项须回到同一官网候选补齐。列表页登记沿用 [网页存档规则](webpage_info/README.md)。本工具只校验收件角色、身份、资源与 SHA-256，晶体学数值比较由 CRIS 独立验证链完成。

## 5. 经授权的程序化表单采集（`capture_http.py`）

用于已授权范围内的 Method 1 与三维单 IR Method 2 采集（需 `requests`、`lxml`）：

```powershell
python capture_http.py --scope '.capture_runs/<会话>/采集范围.json' --mother 'EuAl4 Parent.cif' --only-k SM
```

- `--only-k` 可重复指定；`--request-interval` 设置请求最短间隔（秒）；`--continue-edge-method1` 可从本轮浏览器 Method 1 批次续采。
- 同会话共用锁，遇 HTTP 403/429 保留响应并终止当前脚本请求；已建 IAB 断点的 Method 2 队列沿原 IAB 断点续采。脚本收据与浏览器收据各自独立留存。
