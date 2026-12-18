# 给定均匀场轨道的畴计数

2026-12-18 的独立复算。直接输入为标准群型目录下带第一个 Hall 设置的 230 组通用仿射操作。
四种作用分别是 1、det R、R、(det R)R。仅考虑非零场和 Γ 点。计数无单位。
母群和稳定子都包含全部平移，故可同时除去平移，用点群计算各指数。
对稳定子 H 取每个 g 的 gHg⁻¹。保持 H 的 g 正好组成正规化子 N。
左陪集到共轭稳定子的纤维等势，故 [G:H]=[G:N][N:H]。列向量用分数基，非正交时必须取矩阵逆。
源码以位掩码在现有共轭遍历中累计 |N|，不另行按群名或点群类查畴数。

原检查版的 DISPLAY DOMAINS 在最小输入 PARENT 2、FIELD POLAR 下返回不支持。
新增命令在相同输入给出 2、1、2，立方第 221 号沿四重轴给出 6、3、2。
验证器单独用整数矩阵构造平面和直线固定空间，直接枚举左陪集集合和共轭子群集合，
逐组核对精确操作、中心化平移、固定维数、三个计数和乘法关系，不使用原生输出。
[新命令](domains-verified.json)与[原命令](domains-legacy.json)各检查 920 个输入、2266 个共轭类。
检查版和优化版输出逐字节一致。原接口输出还与上次 check2-fields.json 的 SHA-256 相同。
负例各 6、4 项，覆盖越界母群、错误通道、残留状态和不允许的波矢。5 个命令状态单测和标准群审计也已执行。
标准群审计包括 26 个国际群型、121 个可解及 121 个不可解的整数同余问题。
高剪切无法识别时仍须保留未决。未重跑原版与 IRREP 的全部差异对照。

在重建目录、使用现有 FC 的 Linux 环境中复算。摘要中保存输入、Hall 表、结果和二进制指纹。

~~~bash
bash 源码/build.sh 源码/build/domains-checked checked
bash 源码/build.sh 源码/build/domains-release release
python3 -B 验证/晶体组合/test_commands.py
python3 -B 验证/标准群型/audit/review_standard.py
python3 -B 验证/晶体组合/check_fields.py 源码/build/domains-checked/iso_subgroup 源码/build/domains-release/iso_subgroup DOMAINS
python3 -B 验证/晶体组合/check_fields.py 源码/build/domains-checked/iso_subgroup 源码/build/domains-release/iso_subgroup
~~~

计数不包括非零 k 的反相畴、磁群、壁能、形核路径或任意阶表示。
[逆向记录](../../../results/DOMAIN_REVIEW_20261218.md)仅证明所列原生调用存在。
