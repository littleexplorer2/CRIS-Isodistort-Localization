# Fortran 重建验证报告

2026-12-08 在 Ubuntu 26.04.1 WSL2 用 GNU Fortran 15.2.0 构建检查版和优化版。11 组有效输入分别交给重建程序和同一份 ISO 9.6.1 Linux ELF，输入逐字节一致。两种 Fortran 构建的标准输出也逐字节一致。两边输出的 24 个仿射子群类均逐一匹配，比较使用整数和有理数。另有 7 个不支持或无效输入，在两个构建中都返回明确错误和空标准输出。[精确比较记录](comparison.json) · [比较日志](comparison.log) · [编译器与构建记录](compiler-check.txt)

## 通过的路径

- P1 和 P-1 的 Γ 标量输入复现了平移格与反演的保留或排除。P1 的 GP1GQ1 通用输入也返回了相同的相位核和纯平移子群。
- P-1 的两种等值分数写法产生指数 105 的平移格。另一组混合坐标要求指数 15，检查器拒绝了无混合平移、指数却为 45 的假解，也拒绝了指数为 15 但某列违反相位条件的假解。
- P-1 的偶数相位阶见证保留了两个不可共轭的反演子群与一个纯平移子群。两个反演类的传统群型相同，本例仍可在完整平移格上区分其反演平移陪集。验证器另证奇残数反演区别于零残数，而偶残数移项可以由母相平移共轭得到。
- Pm-3m 的四类轴矢量子群、六类极矢量子群及平凡表示与原始 ELF 相符。传统的 A/C/R 单胞结果使用完整中心化平移格比较。比较记录保存每组的母群共轭变换，分别标出基底、体积指数和中心化倍数。

## 输入与证据独立性

1. 固定输入、原始表示约定与冻结的 Native REA 调用依据。候选标准输入从自行编写的 ISO 命令流取得。Fortran 核心为有限稳定子与整格计算，接受的外部数据是标准输入命令。
2. 独立构建两个二进制，在空工作目录中执行，并保存源码、编译器、依赖、输入和输出的 SHA-256。strace 对所有候选运行核对可见文件访问，成功打开的仅是已记录的运行库和动态链接缓存。环境不设置 ISODATA。[候选冻结清单](run/candidate-freeze.json) · [实际运行库](runtime-dependencies.json)
3. 以候选冻结清单 SHA-256 为索引，在新的原始 ELF 工作目录用同一输入执行。参考进程独立访问官方发行数据库，并在自己的目录写日志或通用 k 缓存。原始发行包全部已登记文件前后 SHA-256 相同。[原生冻结清单](run/reference-freeze.json) · [原生标准输出与访问记录](run/reference)
4. 检查不同设置下的平移核、旋转、仿射平移、逆元、闭包和不变子空间。输出未返回时报告 inconclusive，退出码为 2 并保留结果报告。实测曾无表格的输入确实触发这一状态。[缺失参考退出码证明](diagnostics/inconclusive-exit.log)

源 ELF 的 SHA-256 为 242b2c6ef93b00007d580eef27a4540018d94467e52e9a0cb81c4c835b37ddc8。逆向输入是此前在 WSL 用 REA 7.0.0 和 Ghidra 12.2 生成的固定空间和子群函数证据。实现的基、原点和对称性由本轮数学模型求出。工具流程按这个运行版本的局部可观察合同复现。[数学依据](THEORY.md) · [阶段计划与调用路线](PLAN.md)

## 诊断及修复

初次将 P1 的 GP 模式输入为 GP1，原始 ELF 退出 0 但没有生成子群表。单独运行母群表示目录查询后确认 P1 的物理共轭对标签为 GP1GQ1。只修正命令标签合同，保留第一次的输入、输出和冻结索引，以新标签重新固定输入、构建候选、冻结候选输出，再用完全相同的新输入重跑原始 ELF。对等比较现已覆盖该类。[最初 P1 证据](diagnostics/p1-initial-seal.json) · [表示目录诊断](diagnostics/p1-irrep-command.stdout)

独立审查还发现超长输入可能在空白处截断，及旧版比较器可能在参考缺失时仍退出 0。候选改用非前进读来拒绝截断，旧的超长输入确曾输出一个子群，新版在同一输入下拒绝。比较器对保留的失配标签运行已实际返回 2。两项修复后重新执行对应验证。另用临时合成副本验证了参考进程提前失败、输出格式损坏和缺少记录的路径，每种情况都保留其余十组结果并返回 2。[截断前标准输出](overlong-before.stdout) · [修复后的诊断](run/candidate/overlong-record.stderr) · [比较器退出证明](diagnostics/inconclusive-exit.log) · [三类参考故障对照](diagnostics/reference-error-control.log) · [独立复核](REVIEW.md)

## WSL 重放

命令从新建工作目录运行。SRC 表示交付的源码目录，VERIFY 表示验证目录，DIST 表示独立取得的同 SHA-256 发行目录。若使用本次的 WSL 私有 GNU Fortran，可将 FC 设置为当前工作区中的 work/gfortran。源码的标准构建也可直接使用 WSL 已安装的 GNU Fortran。验证还依赖 Python 3 和 strace。

~~~sh
bash "$SRC/build.sh" "$PWD/build-checked" checked
bash "$SRC/build.sh" "$PWD/build-release" release
python3 -B "$VERIFY/run_cases.py" candidate "$VERIFY" "$SRC" \
  "$PWD/build-checked/iso_subgroup" "$PWD/build-release/iso_subgroup" \
  "$PWD/new-evidence" "$PWD/new-candidate-work"
python3 -B "$VERIFY/run_cases.py" reference "$DIST" "$PWD/new-evidence" "$PWD/new-reference-work"
python3 -B "$VERIFY/compare_groups.py" "$VERIFY" "$PWD/new-evidence" "$PWD/new-comparison.json"
~~~

本报告的精确匹配限定在三种母群、相应的单表示和所列实测输入。其余 227 个母群、任意表示数据装载、非通用 k、磁性、多 k 与耦合表示不在本阶段适用域。程序输出直接给出仿射子群，还需要独立的标准设置识别阶段才能通用地附上官方编号或方向标签。
