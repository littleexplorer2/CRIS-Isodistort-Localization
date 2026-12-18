# ISODISTORT 本地版

ISODISTORT 本地版在当前英文网页功能范围内复现 [BYU ISODISTORT](https://landau3.byu.edu/isodistort.php) 工作流，提供同一计算引擎的**英文网页**与 **Python 会话 API**，用于母相 CIF 加载、子群搜索、对称模式计算、Method 4 结构分解及四格式导出。

计算基于 `resources/isobyu/` 中冻结的 Linux ISOTROPY 程序（`iso`、`findsym`、`smodes`）与通用数据库；官网下载的具体晶体结果仅作独立审计参考，严禁进入本地计算链。最新实测证据见 [验证报告](docs/BUGFIX_VALIDATION_REPORT.md)，推导与适用域见 [理论参考资料库](docs/reference_library/README.md)。

## 1. 快速开始

在 Windows 下从 CRIS 根目录运行（首次部署见 [根 README](../README.md#2-首次部署windows)，共用根 `.venv`，勿在 `ISODISTORT/` 另建环境；`main_requirement.py` 为兼容转发入口）：

```powershell
py -3.10 setup_cris.py install --project isodistort
.\run_cris.ps1 setup_cris.py doctor --project isodistort
.\run_cris.ps1                         # 等价于 .\run_cris.ps1 ISODISTORT\main_web.py
```

终端打印实际访问地址（默认 `http://127.0.0.1:8000/`，占用自动顺延）并尝试打开浏览器。网页操作流程：
1. **Parent CIF**：选母相 `.cif` → **Load**，确认空间群、晶胞与位点。
2. **Types of distortions to be considered**：选畸变类型与物种 → **Change**。
3. **Method 1 / 2 / 3**：填条件 → **OK**；Method 4 则上传女儿相 CIF 做模式分解。
4. **Distortion**：选对应 Method 下载筛选表，或为 Method 1–3 导出结构 ZIP（保存至浏览器下载/另存位置，不自动写入 `output/`）。

## 2. 输入、畸变类型与结果表规则

### 2.1 母相 CIF 与 magCIF 校验

- 取首个含分数坐标的数据块，支持常见点号/下划线/大小写变体，**不自动吸附坐标到理想分数**。
- 普通空间群须与操作表、度量及声明的轨道重数相容；Hall 符号固定设置，国际号仅定群型；缺占位列默认 1，未知值、`[0,1]` 外、不可保真微量占位、关联无序与调制 CIF 均报错；特殊位置因舍入引起重数歧义时须提供更高精度坐标。
- 公度磁结构支持在 `.cif` 中读入 magCIF 站点标签与沿单位晶轴的磁矩分量（$\mu_B$）：缺分量、重名、非有限值或与磁对称操作冲突均报错；显式磁操作须带时间符号；声明 `transform_BNS_Pp_abc` 时按该基与原点校验操作（分数换基须同时给完整操作表，不支持仅矩阵声明）。读取校验不等于完整磁模式分解已支持。
- 等价非标准 basis/origin 会连同晶格、原子和独立物理轨道一起转到 conventional standard setting；若 FINDSYM 不可用并提示 `Diagnostic only`（`parent_orbit_standardization.status=unavailable`），禁止后续搜索、模式计算与子群导出。

### 2.2 畸变类型与物种作用域

- 当前正式支持 **Strain** 与 **Displacive**（修改后须点 **Change** 生效；`Occupational`、`Magnetic`、`Rotational` 及其混合请求明确拒绝）。
- 启用 Displacive 时须至少选中一个母相存在的物种（`all / none / 具体物种` 按此优先级解析）；显式空列表拒绝且不自动扩大为全部。Python 传 `{"displacive": ["Eu"]}` 或 `"*"`/`"all"`，`set_distortion_scope(None)` 恢复默认；HTTP 省略 `scope` 保留原范围。物种按独立物理 Wyckoff 轨道传递，不合并同元素不同轨道。

### 2.3 结果表与候选身份

- Method 1–4 均支持 **Filter**、排序与筛选表下载；新查询或新 Method 4 分解立即令旧结果与下载资格失效，迟到响应不恢复旧表。
- `idx` 仅为当前候选池行号，**不能跨 Method 复用**；完整科学身份由 IR/OPD、空间群、basis、origin、方向与查询上下文共同决定。

## 3. 四种 Method 使用与能力边界

### Method 1：全部特殊 k 点搜索
- 支持按 **Crystal system(s)**（多选 OR）、**Space-group symmetry**、互斥的 **Conventional / Primitive lattice**（按精确点群轨道与格等价分组）及 **Maximal subgroups only** 过滤，返回 `idx / Irrep / OPD / Dir / SG / basis / origin / s / i / k-active`。正式对照须验精确仿射等价，勿仅比 basis 文本。

### Method 2：指定 k 点与参数搜索
- 在 **Specify k point** 选母相允许的 k 点并填齐有理参数后点 **OK**；切换 k 点或编辑 `a/b/g` 立即清空旧候选与模式，须重新提交。
- **叠加 IR 数**：当前仅支持 `1`（`nsup > 1` 明确拒绝）。
- **独立调制数 `nmod`**：仅接受十进制整数 `0..3`（改值点 **Change** 后既有模式与 Method 4 幅度失效）。`0` 为三维公度锁定（保留折叠子胞内全部允许次级 IR）；`1..3` 仅保留单一主 $q$ 的谐波及 $\Gamma$，要求多激活臂生成同一有限循环群，不额外引入第二条独立调制。
- **缺失子群库生成**：勾选 **Generate isotropy subgroups database if missing** 由本机 `iso` 在当前会话生成 `i*.iso`（受 `runtime.generation_timeout` 控制，可通过 **Manage cached subgroup databases** 管理；与网页范围外的 Distortion Generate 无关）。
- 参数波矢按精确分数传给 ISO；若不同星臂或共轭臂在原胞倒格上重合，须改选对应特殊点/线；若方向代号截短无法唯一反查，求解/导出拒绝。

### Method 3：指定目标空间群/点群与子格
- 仅支持 **real-space sublattice（direct）**（`Default` 对空间群用其默认 centering、对点群用 `P`，也可显式选 `P/A/B/C/I/F/R`；**不支持 primitive reciprocal-space superlattice 输入**）。输入基矢连同 centering 须构成母平移格真子格。
- 空间群查询在公共正规平移子格商上枚举 affine embeddings、相对畴及 `strain ⊕ displacive` 耦合见证（Python 返回 `domain_operations` 与 `target_translation_index`），精确 fixed-space 与稳定子交集验证通过的 coupled 候选可选；超商阶/状态上限明确中止，不冒充无解。
- 单 IR 路线当前覆盖特殊 k 与一参数公度线（未穷尽任意/多参数 k）；点群查询仍为单 IR 子集。Python 另提供 `backend.method3.enumerate_constrained_stabilizers(rep, constraints, max_spaces=...)`，在有理表示上精确枚举满足 `C x = 0` 的非零稳定子与交空间基。

### Method 4：已有畸变结构模式分解
- 先通过 Method 1–3 选定候选并成功计算模式，再上传女儿相 CIF：
  - **Atom-matching**：`nearest-site` 在未应变子胞内按物种最小化周期总距离；`robust` 先剔除超过 Å 阈值的边再求最小匹配。
  - **Known origin shift**：仅填女儿相额外分数平移（勿重复填子群原点；程序先算 `(x_parent - o) B⁻¹` 再减额外平移）。
- 输出为分解幅度表（可下载 txt/csv，不可作结构 ZIP 来源）。同一确认模式基可连续分解多个女儿相；变更母相/类型/物种/nmod 或另选候选后须重算模式。
- **歧义拒绝**：出现同种原子并列最优指派（`assignment_tie_species`）或单原子多等距最近像（`nearest_image_tie_indices`）时停止正式反演，不自动搜索滑动原点。
- **幅度与应变约定**：`As` 按未应变参考原胞笛卡尔范数定义，$A_p = A_s / \sqrt{s}$，残差以 Å 计。应变通过满秩极分解求正定度量乘子并按 `B M P` 重建晶胞；斜胞中工程剪切 `q=(E11,E22,E33,2E23,2E13,2E12)` 非 Cartesian 张量分量，`q_raw` 与 `q_unit = normfactor * q_raw` 不可混用。若有限度量相容但无法由线性 ISO 应变列精确重建，`metadata.strain_mode_status` 为 `finite_metric_only`（API 在 `metadata.strain_metric_chart_coefficients` 给出度量坐标，ISO 振幅为空，见 [第三篇第 5 节](docs/reference_library/latex/crystal_distortion_completeness.pdf)）。

## 4. Distortion 导出格式与合同

在 **Export source** 选择单一已计算 Method，可下载筛选表或勾选四种格式导出 ZIP（API 传 `indices` 时省略为全部、显式空值无效、缺号或重号报错）：

| 文件 | 用途与约束 |
| --- | --- |
| `subgroup.cif` | 子群结构与模式元数据（可交给 VESTA）；结构 CIF 可分行保留混占组分与氧化态 |
| `data.isoviz` | IsoVIZ 交互输入；拒绝混占或非满占结构 |
| `Complete modes details.html` | 本地 UTF-8 离线模式详情（无外部脚本，格式键仍为 `modes`；验证器兼容旧 TXT） |
| `topas.str` | TOPAS 结构输入（固定重建晶胞，无应变精修参数；拒绝混占或非满占结构） |

字段、单位、零位移与超空间规则详见 [四种导出格式](docs/reference_library/notes/EXPORT_FORMATS_20261213.md)。ZIP 基于启动时不可变快照生成；支持在候选边界安全取消；若存在未解析或已取消候选，ZIP 内附 `export_candidate_status.json/.txt`，**须核查报告，勿把 ZIP 下载成功等同于全通过**。网页不提供在线查看、Distortion Generate 与 Domains。

## 5. 配置、WSL 运行与会话生命周期

- **唯一默认值入口**：[`resources/config/settings.yaml`](resources/config/settings.yaml)（修改后重启生效），涵盖 `isobyu.*`、`runtime.{web_port,web_idle_timeout,output_dir,temp_dir,timeout,generation_timeout,method3_max_*}` 与 `defaults.*`（Å 距离容差、库边界仿射容差与无量纲残差严格分域）。
- **WSL 隔离与编码**：每个 wrapper 在 WSL `/var/tmp/id-XXXXXXXX` 建独占短目录，只读 ISODATA 与私有生成副本分离；子进程强制 `WSL_UTF8=1`，遇 `Unsupported WSL stdout encoding` 拒绝解析。外部调用超时后该实例立即失效（网页须重新上传母相，Python 须新建 `IsoDistort`）。
- **单用户共享会话**：多标签页按 `revision` 协调，过时操作提示 stale context；上传新母相仅在加载成功后替换状态；导出使用独立快照与任务 ID。点击 **Stop**、关闭末标签页或心跳超时自动停服。Python 用完必须调用 `close()`。
- **wheel 安装**（`isodistort-web`）：运行目录默认 `%LOCALAPPDATA%/ISODISTORT`（Windows）或 `$XDG_STATE_HOME/isodistort`（Linux），可用绝对路径 `ISODISTORT_RUNTIME_ROOT` 覆盖（YAML 绝对路径优先）。wheel 不含根部署器、实验输入或官网归档。

## 6. Python API 与 GD 公开合同

公共入口为 `application.session.IsoDistort`（从 CRIS 根用 `.\run_cris.ps1 .\your_script.py` 运行）：

```python
from pathlib import Path
from application.session import IsoDistort

parent = Path("../CRIS_download/experiment_data/EuAl4 Parent.cif").resolve()
iso = IsoDistort()
try:
    iso.load_structure(parent)
    iso.set_distortion_types(["strain", "displacive"])
    for item in iso.search_method_1():
        print(item.subgroup)
finally:
    iso.close()
```

- 续算模式调用 `search_method_2(chosen_index, candidates=...)`（勿跨池复用索引）；导出调用 `export_subgroups(destination, subgroups=..., formats=[...], compute_missing_modes=...)`（非空目标自动使用 `.isodistort-batch-v1-<digest>.ready` 避免覆盖）。
- `iso.displacement_snapshot()` 返回只读 v1 快照（应用子原点前的基超胞）；GD 同时调用 `backend.export.distortion_formats.cart_normalized_mode_matrix`（要求有限非零列、可逆晶格与正整数 `N`，保证 $\sum\|VA\|^2/N=1$ 与 $a_{\max}d_{\max}=1\,\text{\AA}$，拒绝下溢，详见 [架构合同](docs/reference_library/notes/ARCHITECTURE_CONTRACTS_20261019.md)）。
- `generate_distortion / generate_mixed_distortion / generate_domains` 仅保留为脚本与验证 API；已移除旧 `features`、`backend.api` 转发。

## 7. 科学边界、测试与目录

- **科学边界**：`selectable=false` 或 `unresolved` 候选禁止正式导出；缺失列不猜测补齐，未知 Wyckoff 字母写 `?`；结构与模式须共坐标系并保原子数/体积比/化学计量；理论推导、实现门禁、有限回归、官网对照与 GUI 验收属不同证据层级，互不替代。
- **测试与只读比较**（从 CRIS 根目录运行，需 `--dev`）：
  ```powershell
  .\run_cris.ps1 -m pytest ISODISTORT\tests -q --tb=line
  .\run_cris.ps1 -m pytest tests_repo -q --tb=line
  .\run_cris.ps1 -m tests.validation compare --local "本地.cif" --reference "参考.cif" --json
  .\run_cris.ps1 -m tests.validation batch --local-dir "本地目录" --reference-dir "参考目录" --json
  ```
  `--ignore-atom-order` 启用二分匹配；`--strict` 另需独立参考 SHA-256（`--reference-sha256` / `--hash-manifest`）与字节一致（缺指纹报 `inconclusive`；退出码 0=通过，1=差异/inconclusive，2=输入错误/空批次）。模块测试与长时命令见 [tests/README.md](tests/README.md) 与 [MANUAL_VALIDATION.md](docs/MANUAL_VALIDATION.md)。
- **三层架构与目录**：固定 `frontend/web → application/{session,workflows} → backend/{wrappers,models,tables,utils,messages,input_cif,method1..4,export}`；`tests/validation/` 为唯一只读比较包（生产三层禁止导入）。更多导航：[根 README](../README.md) · [验证报告](docs/BUGFIX_VALIDATION_REPORT.md) · [开发计划](docs/DEVELOPMENT_PLAN.md) · [下载清单](docs/DOWNLOAD_CHECKLIST.md) · [理论资料库](docs/reference_library/README.md) · [agent.md](agent.md) · [根 AGENTS.md](../AGENTS.md)。
