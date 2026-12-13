# 286 个 ELF 地址的续查

WSL 原生路径中的同版 ELF 和初始化 Ghidra checkpoint 用于续查。地址与大小由 ELF 符号表给出，机器字节由可执行 PT_LOAD 区间独立映射。共复核 286 个入口，取得 286 个新结果，尚缺 0 个。第一阶段的 9,229 个地址保持原产物 SHA-256。[续查逐项结果](outcomes.json) · [最终覆盖](../../results/coverage.json)

## 各类结果

- **252 个精确冷片段。** 常规 REA 会把这些地址中的选定对照解析到所属的热函数。新建私有 Ghidra Program 副本后，在 ELF 起止范围内恢复片段，逐项核对载入字节与反编译入口，并拒收包含区间外 p-code 的结果。伪代码可能引用热入口留下的寄存器值，独立函数 ABI 需要调用处的证据。[Ghidra 过程](cold) · [边界脚本](RecoverCold.java)
- **10 个显式回跳片段。** 五个常数分支把 256 写入 EAX，然后跳回热区。另五个片段按无符号规则累加每个记录中至少为 2 的值，同时更新 32 位计数。32 位计数和 64 位累积量按各自位宽取模。循环在下一指针读到零时终止，保留最终 TEST 的标志和热区跳转目的地。已把精确字节、GNU 指令边界及回跳地址相互核对，并验证了重定位和指令变化的对照。语句适用于正常内存访问的片段执行。[回跳证据](cold-tails/summary.json) · [Intel 指令集手册](https://www.intel.com/content/www/us/en/developer/articles/technical/intel-sdm.html)
- **19 个 FMA4 函数。** 在私有 SLEIGH 配置中补齐 AMD 四操作数标量指令语义，用 Kuna 反编译。所有 1,213 条相关指令的机器字节和操作数顺序已经与 GNU 反汇编核对。伪代码保留只舍入一次的融合运算所对应的抽象操作，浮点异常与 MXCSR 状态效应留作边界。此轮为静态复核。[Kuna 与 SLEIGH 记录](fma4/summary.json) · [AMD FMA4 指令手册](https://www.amd.com/content/dam/amd/en/documents/archived-tech-docs/programmer-references/43479.pdf)
- **条件原子更新。** 五个 _dl_mcount 入口从原字节恢复了包含条件 LOCK 的伪代码。共享指令中的一次更新及分支目标记录在单独的核验证据中。[条件 LOCK 核验](mcount/summary.json)

## 复现与证据范围

五个 ELF、数据库与 CRIS 生产求解器均以输入原件管理。续查结果针对编译器冷区和链接运行库。归档与源字节、地址和格式相符的结论来自静态核对。复杂分支的通用行为、浮点环境及并发运行效果没有进行新的原生科学回归。

在原 WSL 工作目录中，可按以下顺序新建输出。冷片段的 Ghidra 环境及路径由脚本记录。FMA4 与分析源文件核查也各自保留可执行脚本。

~~~sh
python3 -B recover_cold.py /path/to/original-wsl-run /path/to/ghidra/support/analyzeHeadless /path/to/new-cold
python3 -B lift_cold_tail.py /path/to/isobyu /path/to/new-cold /path/to/new-cold-tails
~~~

[命令与源码载体核验](source/README.md) · [续查摘要](summary.json)
