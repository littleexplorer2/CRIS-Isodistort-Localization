# 等价畴与稳定子交的复核

2026-12-18。核查只涉及本地发行包的科学计算入口。目标是 vendor/isobyu/iso，
SHA-256 为 242b2c6ef93b00007d580eef27a4540018d94467e52e9a0cb81c4c835b37ddc8。
REA 7.0.0 在 Ghidra 12.2 中按符号读入六段函数指令。文件未改动，已释放分析会话。
[机器记录](domain-calls-20261218.json)保存目标、原生证据包、指纹、符号与逐条调用地址。
在本机 CRIS_REA 根目录的 WSL 中可用下列命令核对。

~~~bash
python3 -B process/followup/check_domains.py
~~~

脚本对本地证据包内这六个函数的入口用 nm 复查，再独立读取 objdump 的直接调用。
两者的调用点与目标地址逐对相同，共 307 项，包含 Fortran 运行时及内存管理。
无法由符号表确定名字的地址保留为空名，未据此猜测功能。直接调用集合没有涵盖间接调用、运行时分支和数据依赖。

| 原生入口 | 已观察到的调用点 | 在独立实现中检验的问题 |
|---|---|---|
| generate_domains_ | 0x484f2a 调用 map_subgroup_ | 对同一子群取不同相对取向。 |
| generate_domains2_ | 0x4842b1 调用 map_subgroup2_ | 坐标变换需保留平移。 |
| get_distinct_domains_ | 0x485ad8 调用 generate_domains2_，0x485ded 调用 same_subgroup_ | 不同态可有相同稳定子。 |
| domains_intersect_ | 0x47a959 调用 generate_domains_，0x47ac73 调用 xrowop2_ | 分开核算群交与固定空间。 |
| domains_intersect2_ | 0x47773c、0x479e2e 调用 generate_domains2_，0x4790a5 调用 xrowop2_ | 单个方向代表不足以穷尽相对畴。 |
| domain_pairs2_ | 0x472fb9 调用 map_subgroup2_，0x47342f 调用 lattice_intersect_ | 耦合的晶格需在同一坐标系比较。 |

第三列为本项目的验证问题。调用点不证明原版使用了共同正规核、动态规划、正规化子计数或某种容差。
独立理论见 Stokes 等有关等价畴的论文（1985，7462–7464 页）、Hatch 等（1989，9283–9286 页）
和 Pérez-Mato 等（2010，式 12–13）。著录、DOI 及版本见 CRIS 资料库 Stokes1985、IsoB080、PerezMato2010。
CRIS 的补充证明给出相对畴和正规核。独立 [Fortran 报告](../重建/验证/晶体组合/DOMAINS.md)
只计时间偶、零波矢的四种均匀场，不把新增命令归为原版接口。
