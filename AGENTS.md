# CRIS Agent Rules

进入 `ISODISTORT/` 后同步读取其 `agent.md` 与 `README.md`。

## 1. 工作区边界与环境

- **跨工作区只读/可写边界**：
  - 数据树位于同级 `../CRIS_download/`：`experiment_data/` 与历史官网归档 `output_compare/` 只读；`webpage_info/` 仅按其 `README.md` 与 `_PAGE_INDEX.json` 维护；新正式官网结果由采集器写入 `official_output/`（仅作独立比较）；实验原件写入 `实验采集存档/`。
  - 本仓库内 `ISODISTORT/resources/isobyu/` 与外部 `GD/` 只读（`GD/` 服从其自身规则，严禁改动 `tianren` 参考笔记本及 `D:\OneDrive\...` 原始数据）。
  - 可改主体为 `ISODISTORT/`（不含 `resources/isobyu/`）。本机 VESTA 快捷方式置于 `launchers/`（Git 忽略）。
- **唯一 Python 环境**：ISODISTORT 与仓库集成测试共用根目录实体 `.venv`（除非用户明确要求，禁止重建或另建环境）。普通命令用 `.\.venv\Scripts\python.exe`；涉及 WSL、网页或相关测试一律用根目录 `.\run_cris.ps1 <Python 参数>`。
- **测试分布与门禁**：仓库部署与架构编排测试放在 `tests_repo/`，科学测试与比较工具放在 `ISODISTORT/tests/`。根门禁命令：`.\run_cris.ps1 -m pytest tests_repo -q --tb=line`。

## 2. 回归与交付规则

- 全量回归、全量官网对照和全量科学验证**仅在用户明确要求时运行**。
- 常规改动按影响面执行：最小反例、定向测试、理论影响核查、架构门禁、打包检查与 `git diff --check`。交付说明须写明实际执行的检查与尚待验证范围。

## 3. 科学计算硬性规则

### 3.1 官网结果与计算输入严格隔离

- 官网结果（`official_output/`、`output_compare/` 及已登记复用件）**仅允许只读比较/审计环节读取**，禁止进入预处理、搜索、筛选、模式构造、归一化、拟合、缓存或导出等计算链，禁止通过夹具、mock、环境变量、旁路文件或预计算缓存间接注入答案。生产与验证执行同一隔离规则。
- 仅允许使用用户在官网也须主动指定的独立输入参数（母相结构、k 向量、IR/OPD、基变换、原点），角色须按当前 Method 判定，禁止从结果文件反推、挑选或补齐输入。通用正式数据库及 `resources/isobyu/` 程序运行结果不属于官网案例答案。
- 科学对照须严格按顺序执行：固定独立输入 → 独立运行并冻结本地输出 → 只读比较官网参考，并记录输入、参考答案、外部资源、源码/配置/依赖版本与输出指纹。发现污染立即作废该次验证、隔离产物、使缓存失效并保留审计证据重跑，禁止修改原始数据或黄金文件。

### 3.2 理论影响核查与验证标准

- 任何修改（含界面、配置、接口、测试或规则）前须判断科学语义影响；输入选择、单位标签、默认参数、坐标约定和数据传递不得按纯界面修改豁免。仅确认无科学语义影响时方可说明理由并只跑工程/文档检查。
- 涉及科学语义时须明确数学对象、物理/晶体学适用条件、符号、单位、坐标与归一化约定，给出可追溯文献推导或本项目完整推导并逐行核对实现；新推导与边界写入 `ISODISTORT/docs/reference_library/` 并同步 `coverage.json`。交付须写明修改点、依据与适用域、推导与实现对应、容差、不变量/正反例证据、验证命令及剩余缺口（不写入规则文件）。
- 按改动选择对应不变量检验（群闭包、晶格对偶、指数与重数、维数、对称性、坐标协变、单位一致、守恒关系、正逆变换与极限），修复须带原缺陷最小反例，新增算法须覆盖边界与不支持输入。
- 禁止将无依据猜测、按材料/标签分支、经验拼接公式或用官网答案拟合的替代算法合入生产；容差须基于数值误差或物理尺度，禁止放宽容差或删例掩盖失败。
- 理论链缺失、假设不成立或数据不足时，必须显式返回不支持、诊断或 `inconclusive`，不得静默猜测或将诊断候选作为正式结果导出。

### 3.3 历史假设与权威结论区分

- 所有科学断言须标明来源类别：“官方文档陈述”“文献结论”“本项目推导”“历史假设/待验证”或“有适用域的近似”。引用须给出可定位来源、章节/公式、版本与实际审读范围；未读原文/证明禁止宣称已核验。
- 沿用历史假设须在邻近注释/说明标明“历史假设，未获证明”并记录来源、适用条件与缺口（不明者写“来源不明”）；已被反例推翻者标为“已否定”并移出生产路径。未证明假设不得进入生产计算。
- 新代理修改模块前须核查 `ISODISTORT/docs/reference_library/coverage.json` 中的来源、证明与审计记录；无记录不代表已证明，历史归档不覆盖当前合同。

### 3.4 论文写作、跨文档符号与证明严谨性规范

编写或修订 `ISODISTORT/docs/reference_library/` 中的理论论文、补充证明与技术说明时，**必须遵守以下统一标准**：

1. **跨文档基矢与符号统一**：
   - 正文默认采用**列基** $A=(\bm a_1,\bm a_2,\bm a_3)$、分数列坐标 $x$、倒易列坐标 $k$、度量 $G=A^\T A\succ 0$、平面波 $e^{2\pi i k^\T x}$ 及左作用平移特征标 $\chi_k(t)=e^{-2\pi i k^\T t}$。
   - 凡为对齐 Python/pymatgen/GD 代码局部改用**行基**（$P=A^\T$ 或 $A_r=A^\T$、行超胞 $B_{\mathrm{row}}=B_{\mathrm{col}}^\T$、满足 $r=P^\T x$、$G=PP^\T$、$k'=B_{\mathrm{row}}k$），必须在节首显式声明，不得静默切换。
   - 同一章节内禁止用同一字母表示不同数学对象（如超空间耦合块统一用 $M_Q$ 或与度量 $H$ 明确隔离）。
   - 超空间推导须显式标明所用相位约定：**位点绝对相位** $\theta_{\mathrm{site}}=Qx+\phi$（变换计入 $M_Q x_j$，不含 $Qn_{g,j}$）或**晶胞整数相位** $\theta_{\mathrm{cell}}=\theta_0+Qn$（变换计入站点回卷相位 $Qn_{g,j}$），两者满足 $\theta_{\mathrm{site}}=\theta_{\mathrm{cell}}+Qx_j$，严禁重复计入。
2. **定理前提完整显式**：
   - 定理、命题陈述本身必须写明全部必要假设：数域（$\R/\C/\Q$）、有限群或有限像、矩阵非奇异/满秩/正定、集合非空、波矢有理、平移子群为完整核 $L=H\cap T$（磁群为**时间偶**纯平移核 $T_+$，不含反平移）、以及基 $B$ 固定还是仅子格 $L$ 固定。
   - 对单操作可行性与多生成元联合可行性（如特殊位置舍入检验）须明确区分，不得将逐项必要条件写成联合充要条件。
3. **严禁证明跳步与充要条件混用**：
   - 双向命题（“当且仅当”/“充要”）必须分别给出必要性与充分性核心步，禁止用“反向也成立”“同理”跳过实质机制（例如星诱导不可约性须明用不同星臂特征标两两互异推出的直和分解；群表示等价须显式包含单位元条件 $\pi_1=\mathrm{id}, A_{1,i}=\I$；正规核有限指数须由陪集置换表示核给出）。
   - 严格区分充分条件与必要条件，避免误用“才”“必然”“仅当”（如协方差绝对可和仅为连续谱密度的充分条件；允许峰在相位正交时一阶强度项仍可为零）。
   - 有限群/有限维结论（同时对角化、对易代数仅为标量、迹类协方差、紧基本域）推广到实数域、无限群或无限晶格时，必须重新核验并显式补写分析前提（如复正则表示 vs 实表示、有限观测域与去均值、单连通区域）。
4. **物理定义、尺度与数值边界明确**：
   - 变形体积比须绑定具体应变定义（伸长应变 $U-I$ 或乘子 $M-I$ 为 $\det(I+e)$，Green--Lagrange 应变为 $\sqrt{\det(I+2E_{\mathrm{GL}})}$）；斜分数坐标下张量无迹条件须按度量 $G$ 缩并。
   - 条件数、误差界与截断半径须写清具体对象与范数（区分 $\kappa_2(G)$ 与 $\kappa_2(P)$、明确球形截断 $\|m\|_2\le M$、区分笛卡尔自由方向与分数方向、区分原始胞全原子加权求和与不对称单元无权求和）。
   - 有理字符或离散算法检验须标明代数适用边界（如 32 个三维晶体点群元素阶属 $\{1,2,3,4,6\}$ 故实字符天然为整数，而非晶体点群或 $k=1/5$ 会出现无理代数整数）。
5. **文献核验与编译闭环**：
   - 所有页码、公式、定量算例与对已发表文献的勘误须经独立精确脚本复算并对照存档原文验证。
   - 修改 `.tex` 证明后须同步运行 `latex/build.ps1` 编译、`audit/check_library.py` 校验，并按影响更新 `coverage.json`、`README.md` 与对应技术说明。

## 4. 文档职责

- 根 `README.md`：跨项目总览与部署；子项目 `README.md`：用户安装、使用、能力与限制。
- `ISODISTORT/resources/config/settings.yaml`：运行时默认值唯一来源；`tests_repo/architecture_manifest.json`：三层架构可执行清单。
- `ISODISTORT/docs/DEVELOPMENT_PLAN.md`：唯一待办清单（常驻“待修的程序漏洞”和“待执行的优化计划”两节）。
- `ISODISTORT/docs/BUGFIX_VALIDATION_REPORT.md`：当前验证缺口、在用证据入口与科学依据。
- `ISODISTORT/docs/reference_library/`：全项目理论资料与证明（`sources.json` 为书目主数据，`coverage.json` 为能力映射，`audit/` 存审计依据，衍生索引由脚本生成）。
- `ISODISTORT/docs/history/`：已完成历史的无损压缩归档（含原路径、SHA-256 与恢复方法，验证可恢复后再精简正文）。
- `ISODISTORT/docs/DOWNLOAD_CHECKLIST.md` 与 `docs/manifests/official_archive_reuse_*.json`：人工下载与归档复用登记；`docs/MANUAL_VALIDATION.md`：长时/手工验证命令。
- 根规则仅维护全仓硬性边界，子项目 `agent.md` 仅补充专属职责与门禁；规则文件禁止记录修复流水账、批次结果或临时进度；删重时须保留唯一权威入口。

## 5. 三层架构基线

- **调用方向**：严格 `frontend → application → backend`。底层不依赖应用层或前端，应用层不依赖前端；前端仅经应用层调用计算、工作流与环境查询。
- **模块与接口边界**：每个模块独立目录并带 `__init__.py`；跨模块仅调用公开入口或 `tests_repo/architecture_manifest.json` 登记的 `public_submodules` / `legacy_scientific_interfaces`，禁止依赖未登记私有符号。`resources`、配置、文档、测试、输出非业务层。新增/迁移/重命名模块须同步清单、调用方、打包配置、来源签名与文档。

```text
ISODISTORT/
  backend/      wrappers/ models/ tables/ utils/ messages/
                input_cif/ method1/ method2/ method3/ method4/ export/
  application/  session/ workflows/
  frontend/     web/
ISODISTORT/tests/validation/   # 唯一只读比较支持包（生产三层禁止导入）
  backend/      config/ paths/ cif/ comparison/ results/
  application/  single/ batch/ workspace/
  frontend/     cli/
```

- **唯一实现与入口职责**：不恢复 `features`、`backend.api`、`frontend.i18n` 旧转发；Python/GD 会话调用 `application.session`，导出计算调用 `backend.export.distortion_formats`。`setup_cris.py`、`run_cris.ps1`、`main*.py` 仅保留部署/启动职责。Method 4 分解归 `backend/method4/decomposition.py`，心化与指数归 `backend/utils/lattice.py`，超胞站点映射归 `backend/input_cif/`。删代码前须核对动态导出、打包、签名与外部 GD 调用。
- **架构门禁**：`.\run_cris.ps1 -m pytest tests_repo/test_layer_boundaries.py -q --tb=line`。代码/模块/打包改动必跑该门禁与对应回归/打包检查；纯文档/规则改动须检查引用、规则一致性与 `git diff --check`。
