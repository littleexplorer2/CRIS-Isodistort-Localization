# ISO 子群计算的 Fortran 实现

这个独立实现接受 ISO 命令的一个子集。原有 IRREP 入口为每个子群同时输出母相坐标中的仿射操作和标准设置证书，包括国际空间群编号、Hall 设置、标准传统基变换和有理原点。编译后的程序使用标准输入与 GNU Fortran 运行库，通用空间群操作表已编入源码。

## 均匀场的扩展接口

在标准输入中按行输入以下命令。这里以六方母相的极矢量为例。

~~~text
VALUE PARENT 194
VALUE FIELD POLAR
DISPLAY ISOTROPY
QUIT
~~~

支持国际号 1 至 230，每个号选用内置表的首个 Hall 设置。SCALAR、PSEUDOSCALAR、POLAR、
AXIAL 分别是时间偶的均匀标量、赝标量、极矢量和轴矢量。三维作用可以是可约表示。
FIELD 与 IRREP 互斥，最近一次赋值生效，换父群会清除所选表示，重选时清除旧 k。
只接受 Γ 的均匀场，不给 FIELD 附加 KVALUE。

ISO-FIELD 1 的 PARENT_HALL 给国际号和 Hall 序号，TRANSLATION_DENOMINATOR 为 12。
每个 GROUP 给非零序参量固定空间维数、惯用胞内操作数和子群指数。OP 前九项按列读旋转，
末三项须除以 12 得母相惯用胞分数平移。所有中心化陪集均保留，操作再加整数平移得到完整子群。
本入口不猜测不可约表示名，不给新标准基证书。它是独立扩展，没有宣称与原版同名命令兼容。
[复算与适用边界](../验证/晶体组合/REPORT.md)

### 给定向量轨道上的畴数

在以上 FIELD 输入中使用 DISPLAY DOMAINS。输出头为 ISO-DOMAINS 1，每个 GROUP 行后增加
DOMAIN_COUNTS 一行，三个整数依次为总态数 [G:H]、不同共轭稳定子数 [G:N]、
每个稳定子对应的态数 [N:H]。H 为给定场值的稳定子，N 为其正规化子。
例如反演母群作用在非零极矢量上给出 2、1、2。三重轴的平面内一般方向可有 3、1、3。
计数限定在给定非零向量的群轨道。固定空间内还可存在连续多个不等价轨道。
这里的轴矢量为时间偶，不能替代磁矩。未知 k、IRREP、反相调制及连续自旋群未纳入这项命令。
[验证记录](../验证/晶体组合/DOMAINS.md)

## IRREP 支持范围

- P1 的 Γ 标量 GM1，以及有理通用 k 的 GP1GQ1。
- P−1 的 Γ 偶/奇表示 GM1+、GM1−，以及有理通用 k 的 GP1。
- Pm−3m 的 Γ 平凡表示 GM1+、极矢量 GM4− 和轴矢量 GM4+。

模型限于一个普通非磁三维表示的非零序参量。通用波矢使用母相倒易原胞基的三个有理分量，约分后的共同分母上限为 4096，相位的阶至少为 3。标准识别需要子群原始平移格和每个旋转的完整仿射陪集代表。

每个国际号采用 Spglib 2.7.0 中顺序最先的 Hall 设置。编号、符号和 Hall choice 一同标明所用约定。搜索使用子群原始平移基，测试整数换基系数绝对值不超过 2 的范围，要求右手基和精确的晶格与操作证书。超界或无证书的查询报错。证书定义到标准 Hall 坐标的变换，基底与原点可能有多个解。输出不要求传统胞为给定度量下的最短胞，也不复刻 ISO 的基底排序和方向命名。[标准识别推导](../验证/标准群型/THEORY.md)

### 二阶平移字符

重建版另设三个选择符。P1 用 LOCAL_ORDER2。P−1 还须给出关于母相原点的反演宇称，
用 LOCAL_ORDER2+ 或 LOCAL_ORDER2-。三个量都是母相原胞倒易坐标，按整数平移约化后，
每项为 0 或 1/2，至少一项为 1/2。以下为奇宇称输入。

~~~text
VALUE PARENT 2
VALUE IRREP LOCAL_ORDER2-
VALUE KVALUE 3,1/2,1/2,0
DISPLAY ISOTROPY
QUIT
~~~

输出沿用 ISO-SUBGROUP 2。此时实维数为 1，平移指数与总指数均为 2。
奇宇称反演结合一项反相平移后保留，故须同步移动标准原点。旧 GP 入口仍要求阶数至少为 3。
这些选择符只在副本中定义，不能作为原版 ISO 的表示标签。
[推导、适用条件与验证](../../results/AFFINE_REVIEW_20261218.md)

## 在 WSL 构建和运行

需要支持 128 位整数 kind 的 GNU Fortran。检查构建和优化构建均已用 GNU Fortran 15.2.0 编译并运行。

~~~sh
FC=gfortran bash build.sh build checked
build/iso_subgroup <<'INPUT'
VALUE PARENT 2
VALUE IRREP GP1
VALUE KVALUE 3,1/4,1/6,1/8
DISPLAY ISOTROPY
QUIT
INPUT

FC=gfortran bash build.sh build-release release
~~~

## 输出格式

IRREP 首行 ISO-SUBGROUP 2 标记原有格式。

- TRANSLATION_INDEX 是子群平移格相对于母相原始平移格的指数。BASIS 的九个整数按列给出该子群的原始平移基 A。
- GROUP 后三个整数依次是固定空间维数、操作陪集代表数、母群到子群的总指数。
- STD 依次输出国际空间群编号、Hall 序号及 Hermann–Mauguin 短标号。STD_HALL 输出 Hall 符号。STD_CHOICE 输出该 Hall 设置的 choice，空值用连字符表示。
- STD_BASIS 的九个整数按列给出右手传统基矩阵 B。STD_ORIGIN 的前三个整数是原点分子，第四个整数是共享的正分母。两者满足 x_parent = B x_standard + o，其中 o 用母相分数坐标表示。
- OP 的前九个整数按列给出矩阵 R，后三个整数给出母相分数坐标中的平移 t。结合 A 生成的全部平移，OP 所表示的 x ↦ Rx+t 给出整个子群。
- 一次查询可打印多个 GROUP，顺序由枚举决定。可用完整仿射子群或母群中的共轭变换对照两次结果。

## 源码与验证

src/irrep_catalog.f90 保存支持的母相与表示模型，src/phase_lattice.f90 求平移核，src/subgroups.f90 求固定空间和稳定子。src/standard_identification.f90 匹配标准群型，src/setting_math.f90 执行整数与有理数原点求解。[第一阶段仿射子群验证](../验证/REPORT.md) · [本阶段标准群型验证](../验证/标准群型/REPORT.md)

src/hall_catalog_data.f90 从 Spglib 2.7.0 的通用空间群数据库导出。表内含 230 个国际号及其首个 Hall 设置的全部常规胞操作。Spglib 用于导出数据，运行程序无需安装。数据许可和可复现的导出过程随附。[数据许可](HALL_DATA_LICENSE.txt) · [表生成器](../验证/标准群型/generate_hall_catalog.py)
