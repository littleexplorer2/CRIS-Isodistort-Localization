# ISODISTORT 理论参考资料库

本库为 CRIS 科学计算提供可追踪的文献、数学合同与证明入口。检索摘要不作为证明；新增或修改证明须遵守仓库根 [AGENTS.md](../../../AGENTS.md) 第 3.4 节的跨文档符号与严谨性规范。

## 1. 本地文献查询

打开 [文献索引](文献索引.html)（另有 [表格版](文献索引.csv) 与 [筛选记录](audit/paper_search_20261218.json)），支持按作者、年份、DOI、晶体名或中文笔记筛选，并区分本地副本、逐页核读、直接相关缺文、会议摘要与待补项。离线查询依赖同级 `pdf/` 目录；第三方全文留在本机（Git 忽略），馆藏副本（`institutional_copy`）限个人研究使用，切勿对外发布。

## 2. 三篇证明论文与技术附录

三篇论文均为项目技术论证（未经独立同行评审），仅在显式列出的数学假设下成立，不替代外部二进制、数据库、GUI 或浮点容差分支的形式化认证：

- **理论框架**：[isodistort_theoretical_foundations.tex](latex/isodistort_theoretical_foundations.tex) · [PDF](latex/isodistort_theoretical_foundations.pdf) — 空间群、物理表示、Method 1–4、调制、幅度、畴、子群树、衍射与导出的统一推导。
- **补充证明**：[unsupported_algorithm_proofs.tex](latex/unsupported_algorithm_proofs.tex) · [PDF](latex/unsupported_algorithm_proofs.pdf) — 精确稳定子与有理见证、平移格与谐波、周期匹配、模式身份、斜晶格应变、非公度微观模式与有界搜索完备性。
- **分类、组合与完备性**：[crystal_distortion_completeness.tex](latex/crystal_distortion_completeness.tex) · [PDF](latex/crystal_distortion_completeness.pdf) — 对照 26 类能力合同，证明有限群受约束稳定子枚举、正定度量坐标，并分析非线性、非周期、随机场与逆问题可解条件。
- **技术附录与 Lean 证明**：[technical_appendix.pdf](latex/technical_appendix.pdf) · [CrystalMethods.lean](audit/CrystalMethods.lean) — 汇编方法勘误、架构合同、Method 2 选样、四种导出格式与 Lean 4 代数证明。

**跨文档符号约定**：正文默认列基 $A=(\bm a_1,\bm a_2,\bm a_3)$、列坐标 $x,k$、度量 $G=A^\T A$、左作用特征标 $\chi_k(t)=e^{-2\pi i k^\T t}$；局部对齐代码改用行基（$P=A^\T, B_{\mathrm{row}}=B_{\mathrm{col}}^\T$）或改用晶胞整数相位（相对位点绝对相位相差 $Qx_j$）之处均在节首显式标注。

## 3. 核心文档与审计索引

- **主数据与映射**：[sources.json](sources.json)（唯一可编辑书目主数据）、[references.bib](latex/references.bib)（脚本生成）、[coverage.json](coverage.json)（26 类能力↔来源↔证明↔模块映射）。
- **笔记与合同**：[ANNOTATED_SOURCES.md](notes/ANNOTATED_SOURCES.md)、[READING_20261218_LIBRARY.md](notes/READING_20261218_LIBRARY.md)、[METHODS_EVIDENCE_20261213.md](notes/METHODS_EVIDENCE_20261213.md)、[ARCHITECTURE_CONTRACTS_20261019.md](notes/ARCHITECTURE_CONTRACTS_20261019.md)、[EXPORT_FORMATS_20261213.md](notes/EXPORT_FORMATS_20261213.md)、[METHOD2_TARGETED_EVIDENCE_20261020.md](notes/METHOD2_TARGETED_EVIDENCE_20261020.md)。
- **审计记录**：[THEORY_CODE_AUDIT.md](audit/THEORY_CODE_AUDIT.md) · [implementation_audit.json](audit/implementation_audit.json)、[QUALITY_REVIEW.md](audit/QUALITY_REVIEW.md)、[LIBRARY_RETRIEVAL_20261218.md](audit/LIBRARY_RETRIEVAL_20261218.md)、[author_coverage.csv](audit/author_coverage.csv)、[validation.json](audit/validation.json)、[download_manifest.json](audit/download_manifest.json)。历史轮次记录保留在 `audit/` 中供追溯。

建议阅读顺序：官方帮助与 `Campbell2006` → `Stokes1991`、`Hatch2002`、`Stokes2013`、`Stokes2017` → `PerezMato2010`、`Magnetic2012`、`Amplimodes2009`、`Spglib2024`。

## 4. 复现与校验命令

从 CRIS 根目录使用已有 `.venv` 运行（勿重建环境）：

```powershell
.\.venv\Scripts\python.exe ISODISTORT/docs/reference_library/audit/acquire_sources.py   # 可用 --ids 限定条目
.\.venv\Scripts\python.exe ISODISTORT/docs/reference_library/audit/build_catalogue.py
& ISODISTORT/docs/reference_library/latex/build.ps1                                     # 可用 -Latexmk 指定路径
.\.venv\Scripts\python.exe ISODISTORT/docs/reference_library/audit/check_library.py
.\.venv\Scripts\python.exe ISODISTORT/docs/reference_library/audit/check_mathematical_examples.py
```

编译依赖本机 TeX Live（`latexmk`、XeLaTeX、BibTeX 与 Fandol 中文字体），PDF 提取依赖 `pdftotext` 与 `pdfinfo`（不伪造扫描件 OCR）。新增或修改算法约定前须先同步本库证明与 `coverage.json`，再进行实现与科学验收。
