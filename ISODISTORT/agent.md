# ISODISTORT Agent Rules

适用于 `ISODISTORT/`；全仓硬性规则、科学隔离、理论核查、论文严谨性规范与三层架构基线见仓库根 `../AGENTS.md`。

## 1. 产品范围与边界

- **功能边界**：在当前本地英文网页功能范围内本地化复现 [BYU ISODISTORT](https://landau3.byu.edu/isodistort.php)。官网存在但当前网页未提供的功能（在线晶体查看、Distortion Generate、Domains、多语言切换）暂不新增；存档 HTML 仅作验证证据，不扩大产品范围。
- **结果声明边界**：算法须在声明的输入域内成立；有限母相或候选通过仅覆盖已测域，不得宣称全晶系或任意晶体科研级精度。
- **数据与配置路由**：
  - 官网存档位于同级 `../CRIS_download/`（`webpage_info/`、`official_output/`、`output_compare/`），遵循根规则只读隔离。
  - 官网批次输入：`docs/manifests/`；机器报告/checkpoint：`output/validation/`（不提交）；比较参数：`tests/validation/config/settings.yaml`；长时命令：`docs/MANUAL_VALIDATION.md`；用户说明：`README.md`。
  - 运行时默认值统一写 `resources/config/settings.yaml`，经 `get_config()` 读取。
  - 网页与 Python API 共用 `application/session/`，交互工作流归 `application/workflows/`，共享英文文案归 `backend/messages/`（`/api/messages` 不参与科学参数或标签转换）。

## 2. 子项目模块职责

依赖方向与可执行清单以根 `../AGENTS.md` 和 `tests_repo/architecture_manifest.json` 为准：

- `backend/wrappers/`：iso/findsym/smodes 调用、WSL 暂存与 ISO 缓存；`models/`：模式、来源与物理类型/相路径合同；`tables/`：CDML、Kovalev、k 点与空间群/Hall 表；`utils/`：精确晶格、仿射嵌入、k/格相容、解析、配置、异常、自检；`messages/`：共享英文消息。
- `backend/input_cif/`：CIF 读取、坐标变换与对称验证；`method1/`：特殊 k 搜索、畴与 occupational 边界；`method2/`：指定候选求解、superspace 与母子胞映射；`method3/`：任意 k/格搜索、Inverse Landau/COPL 与 coupled 见证；`method4/`：模式分解（`decomposition.py`）、应变与回代；`export/`：导出合同与 writer。
- `application/session/`：唯一 `IsoDistort` 会话 API 与发布协调；`application/workflows/`：交互动作、会话锁/revision、上传与导出任务合同。
- `frontend/web/`：HTTP/JSON/文件响应、英文页面与浏览器生命周期。
- **根目录固定保留文件**（不得移入子目录）：`.gitignore`、`agent.md`、`main_requirement.py`、`main_web.py`、`pyproject.toml`、`README.md`、`requirements-dev.txt`、`requirements.txt`。

## 3. 科研、理论与验收专属门禁

1. **官网对比前核验**：必须核查结果表、独立输入记录、候选全集与完整身份；缺漏、误下或覆盖须列明补齐项并暂停依赖该证据的结论，严禁回填计算。
2. **精确代数与文献交叉验证**：优先用精确整数/有理数核验仿射作用、格对偶、k-star/小群、IR/OPD、Wyckoff 轨道、超胞、setting/origin 与 superspace 不变量。查阅 Stokes/Campbell/Hatch 论文、International Tables、权威晶体学文献及 `docs/reference_library/`（使用前核对审读层级与证明假设），显式核对第三方库的 Hall/HM、原/惯用胞、主/被动与行/列约定。
3. **诊断与正式候选隔离**：诊断候选必须 `selectable=false`，仅在理论依据、输入假设及真实 route/modes 均验证通过后才允许转为可选结果。
4. **身份、并发与导入**：跨模块用绝对导入；目录/入口变更须同步 `tests/` 根目录审计脚本的源码指纹。候选身份须使用完整科学身份与查询上下文（不得仅凭目录名、下标或 `id()`）；并发变更遵守 session lock/revision，不复用不兼容缓存。
5. **比较器与测试**：`tests/validation/` 单对与批量共用同一只读比较器；默认比科学语义，严格模式须同时满足语义、参考 SHA-256 与字节一致；空批次、解析失败或非有限容差不得通过。CIF 须可被 VESTA 解析、`.isoviz` 符合 IsoVIZ 结构（无 GUI 时仅报静态验证）。
6. **测试命令**：改动代码或配置后先跑受影响 pytest；完整套件从 CRIS 根运行 `.\run_cris.ps1 -m pytest ISODISTORT\tests -q --tb=line`（全量批次授权规则见根 `../AGENTS.md`）。
