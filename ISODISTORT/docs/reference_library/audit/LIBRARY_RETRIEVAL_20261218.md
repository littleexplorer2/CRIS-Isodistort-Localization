# 两馆原文复核与定向验证

2026 年 12 月 18 日。对应 [逐页核读笔记](../notes/READING_20261218_LIBRARY.md)、[全文及版本索引](../文献索引.html)、[馆藏检索记录](paper_search_20261218.json) 和 [本轮来源与运行指纹](library_retrieval_20261218.json)。此处的分母是本轮开始时尚待处理的 72 项，不能据此推断三位作者所有相关著作已穷尽。

## 取得和核读的版本

| 本轮状态 | 项数 | 处理 |
| --- | ---: | --- |
| 取得完整原文的 PDF | 46 | 逐页核读所附版本，含 B075 的完整期刊版 |
| 出版社在线全文 | 1 | B044 为 GROUP 24 会议录第 383–386 页，完整阅读四页，保留出处和笔记，未取得可存档文件 |
| 原刊发表的会议摘要 | 2 | B288、B313 各核读整张原刊页，只作摘要引用 |
| 未取得原文 | 23 | 13 项直接相关，10 项外围相关，逐项保留入口和实际障碍 |

本轮 48 个 PDF 共 696 个物理页，包括封面和馆藏附页。深圳馆优先项 B008、B043、B065、B082、B094、B124、B130、B131、B152、B155、B164、B167、B178、B179、B180、B181、B183、B193、B196 全部取得。两馆检索按文章身份去重。B075 已核对旧扫描所缺的第 64 页，旧版仍以原指纹保留。B068 按原刊列全 11 名作者并以 1996 年作为发表年。B167 区分在线时间和卷年。B274 采用原刊署名顺序。没有把书目命中、题名近似的异文、附带摘要或单独发表的补充数据算作已阅全文。

直接相关的待补项为 B001、B027、B034、B057、B085、B088、B129、B146、B147、B268、B269、B271、B281。外围相关的待补项为 B019、B163、B177、B186、B187、B194、B200、B201、B227、B245。ScienceDirect 的 B019、B057、B129、B163、B187 停在机构选择或人机验证，IOP、RSC、De Gruyter 等入口另有授权限制。馆藏检索未命中或未能完成登录均不证明没有馆藏。压缩包“本轮待补.csv”另列只有在线版的 B044，共 24 项缺本地副本。

## 三篇正文的证据与反例

1. [主文](../latex/isodistort_theoretical_foundations.pdf) 的 sec:selection、sec:realcount 按有限群阶对位点诱导求内积，区分极矢量模式、三次对称幂与反对称梯度项。B132 的二维例若以表示维数代替群阶会放大五倍。B093 第 147–148 页的层群例说明平面内和法向梯度必须分开。B094、B155 的独立复算在 225 号 W 点和 166 号 F 点分别使用阶 3072、48 的有限商。按 Frobenius–Schur 指标、三次不变量数、Lifshitz 项数排列，W₁、W₅ 依次为 (1,0,0)、(1,0,1)，F 点有一组 (1,1,0) 和三组 (1,0,0)。sec:average、sec:walls、sec:magforget 区分畴分数、带装饰的实际结构、壁面法向和时间反演。
2. [补充证明](../latex/unsupported_algorithm_proofs.pdf) 的 sec:covariant 结合 B075 原刊重新证明有限轨道上向量多项式的插值和群平均。稳定子允许的次级方向可由协变项取得，实际耦合强度仍需能量模型。sec:molien 以 B093 式 (12) 的常数项为反例，随后独立用 B137 表 2a 的生成元闭包。三支 M 臂的共同平移核指数是 4，表示像阶为 192。二、四、六次不变量维数为 1、5、11。只取点部得 2、9、26，表 4b 的十项也不足以张成六次空间。sec:lifts、sec:specialize 给出仿射乘法规约与波矢特化的判据。sec:strainrelax 从含正耦合项的能量重新求驻点，自由应变为 −C⁻¹λη²，四次项系数变成 b−2λᵀC⁻¹λ，要求相应刚度块正定。夹持条件不得套用自由消元。
3. [第三篇](../latex/crystal_distortion_completeness.pdf) 的 sec:pivotstrain 结合 B002、B007、B008。在共同笛卡尔参考系中跨胞连接须使用相容周期像。共享顶点的差分保留 E(pᵢ−pⱼ)，E 为无量纲对称小应变，位移和枢轴坐标同为长度，小转角用弧度。不同的消元可保留同一核却把单列奇异值从 √5 变成 √2。共棱铰链运动能使共享点均方根位移为零，归一化裂分无定义。sec:decor 对 B167 的固定骨架按 48 个置换枚举，禁相邻 B 后，含 2、4、6 个 B 的轨道数分别为 21、492、3201，排除平凡点群后为 17、123、310。B068 的 fcc [001] 与 [111] 等比例层序在平移平均下单点占位同为一半，最近邻相关分别为 −1/3 与 0。sec:phonon、sec:probes 区分几何许可、能量稳定、有限观察尺度和结构可辨识性。这些推导没有引入通用刚体模式求解器。原始数据不能决定的量仍列为不可辨识。

各段的具体原刊页、公式和适用范围见正文与逐页笔记。书目主数据为 sources.json，能力映射及实现审计分别由 coverage.json 和 implementation_audit.json 记录。图表、附录、参考文献按取得版本查阅，未取得的独立补充附件不在范围内。

## 本地程序的科学合同

### 表头决定字段含义

入口为 HTTP → workflows → session → IsoWrapper，表的唯一解析函数是 backend/utils/text_parser.py 的 parse_irrep_table。ISO 在 Irrep、Dim、Active 之外还能给出 k vector、Lan、Lif 等列。旧版把 225 号 W 点的扩展表读成唯一一行 W5、维数 1、活跃，166 号 F 点读成空表。实际 W5 为 12 维且不活跃。对原始文本重放，普通表与扩展表分别返回一致的 5 行和 4 行。新版按列名取值，未要求 Active 的底层读取允许缺列并返回未知。生产入口显式要求该列，截断、非法数值和程序报告的命令错误不得默认为成功。此改动不重定义原生 Active。证据见本轮目录 review1/reproduce-parser/stdout.txt 和 after-parse.json。

### 平移特征标与带正负号的星

沿用 backend/utils/lattice.py 的心化原胞矩阵 P，按行写原胞直格基，k 为惯用倒格中的列坐标，平移相位为 exp(2πi nᵀPk)。backend/tables/kpoints_official.py 将仿射星臂的常数项按原胞对偶格取模，连续变量的斜率不取模。通过 backend/utils/opd_format.py 的 reciprocal_point_rotations 复用点群作用。对 ±k 的完整星，在代入有理参数前后比较平移字符等价类。IsoWrapper 的表示与子群请求在使用带参数的表之前调用共同的 _resolved_star。缺 STAR、轨道不全或一般点退化均须诊断，不能猜一个特殊标签。小数先按字符串转换为精确分数。原生命令即使进程退出码为零，有错误信息时仍拒绝结果。

例如 P1 的 (1/2,0,0) 使成对的共轭臂并合，一般点实二维表与特殊点实一维表不可互换。221 号的一般点落在对称面也能触发同一检查。1/3 不并臂，但三次谐波可回到 Γ，故此检查不判定所有高阶共振。十个母空间群的 71 个带参模板按 1/73、3/89、5/101 的相应前缀复算，无模板报错。20 个定向例在 P、C、A、I、R、F 心化下与 spglib 独立作用的有符号星核对。精确有理判定不使用近似合并容差。见 review1/star-audit、checked-star.json 和 smoke.json。

### 实表示投影

backend/models/iso_mode_models.py 的 build_site_irrep_projectors 检查有限位点群及有理字符输入。令 d=χ(1)，h=Σχ(g)²/|F|，ν=Σχ(g²)/|F|，实不可约行要求 (h,ν) 属于 {(1,1),(2,0),(4,−2)} 且 h 整除 d。检验互逆、循环迹、整数迹、标签和正交条件，再按 d/(h|F|) 加权 χ(g⁻¹)R(g) 求极矢量同型投影。这些是必要条件，不能认证任意外部字符表来源。旧实现允许在极矢量上投影为零的坏行，改前 5 项中 4 项未拒绝错误输入，见 model-before.xml。C₃ 的 (2,−1,−1) 仍投影出二维平面，余轴一维。只改变位点模型核验，不推及所有模式生成路径。

### REA 和 Fortran 重建

逆向记录、推导及测试定位见 CRIS_REA/results/AFFINE_REVIEW_20261218.md。原始二进制与通用数据只读。取子群平移基列矩阵 B，仿射代表 gᵢgⱼ=(I|Bnᵢⱼ)gₖ。verify_nongamma_subduction.py 必须先验 DᵢDⱼ=T(nᵢⱼ)Dₖ 和 DᵢT(e)=T(B⁻¹RᵢBe)Dᵢ，核对整数幺模共轭、交换、单位元提升和周期，再在已证明周期为 12 的有限商上平均。四次旋转的标量序列 (1,1,−1,−1) 投影残差为零，平方关系却不成立，见 old-nongamma.json。沿用 256 ulp(1) × 12 × m × n² × max(1,‖M‖∞²) 的残差门限，m 是代表数，n 为表示维数。未据此认证病态矩阵或其他周期。原有 170 项矩阵的历史证据未在本机找到，本轮没有重放。

重建源码 main.f90、subgroups.f90 增加 LOCAL_ORDER2 和带 ± 宇称的独立分支，仅适用于 P1、P−1 的非零二阶平移字符。b=2k mod 2，平移核 b·n≡0 (mod 2) 指数为 2。若原点反演特征值为 s，带平移的反演须满足 s(−1)^(b·n)=1，原点可取 n/2。以精确字符核、列基、原点和全部仿射操作集为判据，保留原 GP 分支的适用域。这是本项目独立推导的功能，没有据此声称恢复了原程序通用算法。

## 验证结果及复核入口

工作区为 E:/CRIS 和 E:/CRIS_REA。下称本轮目录指 ISODISTORT/output/validation/library-retrieval-20261218。输入来自独立合成群和有理参数、已列明的原文模型、只读通用 ISO 9.6.1 及其数据。未从官网案例结果中取数、补候选或选择输入。本次没有运行官网对照。Python 3.12.5、spglib 2.7.0，WSL 使用 GNU Fortran 15.2.0。源码、二进制、配置、测试和输出指纹见同名 JSON。两仓库均有先前未提交的修改，HEAD 单独不能重建当前快照。

| 检查 | 结果和界限 |
| --- | --- |
| Python、架构、wheel、网页签名 | targeted-4.xml 共 319 项，318 通过，1 项依赖原生 POSIX shell 跳过。保留运行中 1209 条警告的计数 |
| 本机原生 ISO 调用 | smoke.py 八项满足预期，含 0.2、1/3、二阶退化、超大分数报错、221 号对称面、2 号 X、166 号 F、225 号 W |
| REA 表示核验 | 12 项通过，含螺旋平方、非零提升、错误共轭及伪零投影 |
| Fortran 两种构建 | 各 42 个合法例，输出逐字相同，7 个不支持输入按预期拒绝。另跑 5 项命令测试和 3 个参考故障分支。指纹见 order-two.json |
| 文档 | 三篇各 25、20、24 页，实引 133 项。三份编译日志未见未解引用或溢出。抽看主文第 7、17 页，补充证明第 4、7 页，第三篇第 11–13、15 页。参考 [文档检查结果](validation.json) |
| 未运行 | 全量回归、全量科学验证、全量官网对照、GUI、Lean 重验、材料级刚性与动力学求解。未将例证提升为任意晶体或任意波矢的实现保证 |

CRIS 根目录以 PowerShell 7 执行的定向检查如下。

```powershell
$env:GD_ROOT = 'C:\Users\devou\OneDrive\Desktop\GD'
.\run_cris.ps1 -m pytest ISODISTORT/tests/backend/test_models.py ISODISTORT/tests/backend/test_utils.py ISODISTORT/tests/backend/test_wrappers.py ISODISTORT/tests/backend/test_tables.py tests_repo/test_layer_boundaries.py tests_repo/test_isodistort_wheel.py tests_repo/test_web_audit_signature.py -q --junitxml=ISODISTORT/output/validation/library-retrieval-20261218/targeted-4.xml --tb=line --disable-warnings
.\run_cris.ps1 ISODISTORT/output/validation/library-retrieval-20261218/smoke.py
.\.venv\Scripts\python.exe -B -m unittest discover -s E:\CRIS_REA\results\prior\tests -p test_nongamma_subduction.py -v
.\.venv\Scripts\python.exe -B ISODISTORT/docs/reference_library/audit/build_catalogue.py
.\ISODISTORT\docs\reference_library\latex\build.ps1
.\.venv\Scripts\python.exe -B ISODISTORT/docs/reference_library/audit/check_library.py
git diff --check
git -C E:\CRIS_REA diff --check
```

在 WSL 的 CRIS_REA/重建 目录，将 out 指向本轮目录，构建与验证命令为

```bash
bash 源码/build.sh "$out/checked" checked
bash 源码/build.sh "$out/release" release
python3 -B 验证/check_order_two.py "$out/checked/iso_subgroup" "$out/release/iso_subgroup"
python3 -B -m unittest discover -s 验证/晶体组合 -p test_commands.py
python3 -B 验证/test_reference_gate.py 验证 验证/run
```

## 交付快照

桌面保留同名 ISODISTORT-计算原理证明与引用论文-20261217.zip，内容更新至 2026 年 12 月 18 日。01_计算原理证明 包含正文三篇及既有技术附录 30 页。02_引用论文 中 177 份文献 PDF 合计 1973 页，其中 173 份完整本地核读版本、2 份会议摘要、1 份旧扫描和 1 份同文其他版本。计数按文件，同文不同版本不增加已读论文数。含有馆藏访问标记的副本限个人研究使用。未改原始 PDF 字节。

桌面文件 SHA-256 为 `ea5b14cdd71cfcd75959a194d0448944a878adb830f8fbcd533468fd3a3c3bfe`。CRC、两个顶层目录、181 份 PDF 与工作区和校验表的逐份 SHA-256、HTML 和笔记内相对链接、49 条笔记和 24 项待补离线副本均已复核。历史包保留在本轮前一验证目录。文献索引为 361 条检索或版本记录，文献库 204 项来源包含非期刊资料。收录和实引、在线和本地、论文和会议摘要分别统计。

## 未提交代码的统计口径

以两仓库当前 HEAD 为基线，对跟踪文件使用 git diff --no-renames --numstat HEAD，对未跟踪且未忽略的相应源文件逐行计入新增。含本轮前已存在的工作树改动，不能全部归给本轮。未计 PDF、论文、书目数据、校验清单和运行产物。

| 范围 | 文件 | 新增行 | 删除行 |
| --- | ---: | ---: | ---: |
| CRIS 的 frontend、application、backend，含网页源码 | 27 | 1717 | 627 |
| REA 重建源码和构建脚本 | 5 | 174 | 68 |
| CRIS 定向和其他既有测试改动 | 19 | 1417 | 28 |
| 资料库审计与书目脚本 | 5 | 295 | 7 |
| REA 测试、验证和分析脚本 | 8 | 501 | 21 |
| 合计 | 64 | 4104 | 751 |

前三层程序与重建源码合计新增 1891 行、删除 695 行。其余为测试、审计及书目工具。按增加和删除分别报告，修改一行会分别产生一条删除和一条新增。
