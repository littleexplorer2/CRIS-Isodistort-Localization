# ISOTROPY Linux ELF 的 WSL 逆向结果

[非 Γ 表示、仿射乘法及二阶平移字符](AFFINE_REVIEW_20261218.md)

[等价畴的原生调用核查与独立复算](DOMAIN_REVIEW_20261218.md)

本轮在 Ubuntu WSL2 的 Linux 文件系统中单独建立工作目录，从 BYU 直接下载 Linux 发行包。从新的 Ghidra Program 生成五个 ELF 的逐函数输出，并对正常命令入口进行原生观测。原始包、程序和数据库的 SHA-256 见本轮来源记录。[BYU Linux 发行页](https://iso.byu.edu/isolinux.php) · [下载记录](../process/acquisition.txt) · [文件指纹](../process/source.sha256)

[序参量、设置与子群相等的原生调用核查](FIELD_REVIEW_20261218.md) 补充四个数学入口的指令地址和证据范围。

## 从函数名或地址查找

五个 ELF 有 **9,515** 个不同的 FUNC/IFUNC 定义地址。第一阶段取得 **9,229** 个地址的伪代码，续查此前的 286 个地址后新增 **286** 个。当前 9,515 个地址均有 WSL 本轮取得的静态伪代码。 第一阶段还列出 187 个符号表外的 Ghidra 入口。

用文本编辑器打开函数索引，按 ELF 名称、函数名或十六进制地址查找。archive_member 指向归档内对应的伪代码。每个地址保留实际方法、静态状态和指纹。冷片段按 ELF 符号和可执行字节范围生成，涉及主函数的入参寄存器仍须结合调用处解读。[函数索引](function-index.tsv) · [代码归档](native-code.zip) · [覆盖清单](coverage.json) · [286 项续查的证据及边界](../process/followup/README.md)

优先查找以下入口。路径和调用者均由本轮 ELF 及所列证据限定。

- **iso** 的入口是 MAIN__（0x401955），DISPLAY ISOTROPY 进入 isotropy_display_isotropy_（0x4332d5）。定位文件的 get_isotropy_file_（0x41c3b4）和 get_isotropy_filename_（0x48c725）有可读伪代码。新计算进入 get_isotropy_（0x4876fe）。[逐调用机器码](../process/iso/witness/call-sites.json)
- **findsym_cifinput** 的正常输入经过 read_cifv_（0x409d93）和 wyckoff_expand_（0x413343）。输入为两个独立站点的三斜反演结构时，生成四个站点，逐站点坐标满足分数坐标下的反演关系。[运行观测](../process/auxiliary/witness/observations.json)
- **findsym** 的已观察识别入口是 find_symmetry5_（0x427eea）。使用上述结构的有效文件输入时返回空间群 2。移动一个反演配对站点后返回空间群 1。对于本次使用关键字的输入，经标准输入送入时程序输出诊断且退出码仍为 0。[运行观测](../process/auxiliary/witness/observations.json)
- **smodes** 的观测覆盖 get_irreps_、project_ 和 project_vector_。立方单站点在 Γ 得到三个均匀平移模式。在 X＝(0, 1/2, 0) 的实测结果中，两个输出块的配对位移反相，超胞体积均由 64 Å³ 加倍到 128 Å³。[运行观测](../process/auxiliary/witness/observations.json)
- **comsubs** 的观测覆盖 magic_strain_ 和 id_subgroup_。相同的立方结构在指数 1 返回空间群 221，主伸长比均为 1，原子重排为 0。将伸长比下限提高到 1.05 后，候选数为 0。[运行观测](../process/auxiliary/witness/observations.json)

## ISO 的特殊 k、通用 k 和缓存

相同的 DISPLAY 路径在本轮的三个 GDB 见证中分流。空间群 221 的 GM4− 见证从发行包已有的表显示六行。空间群 2 的 GP1 冷启动在用户接受计算后进入 get_isotropy_，再查找或识别子群。相同参数的后续进程读取已有缓存。拒绝首次计算时没有创建缓存，随后可正常退出。GDB 记录了实际入口和返回地址，GNU objdump 用 x86-64 相对调用指令核对目的地址。这里只覆盖所列单 IR、非磁、普通命令路径。[原生输入与结果](../process/iso/witness/findings.json) · [实际调用点](../process/iso/witness/call-sites.json) · [BYU 命令手册](https://iso.byu.edu/isotropy_doc.php)

两个 k 用同一个目录时生成 i0002600.iso 和 i0002601.iso。在另一个空目录里先计算第二个 k，会用 i0002600.iso。两份已冻结缓存的第二行分别为 35、21、15、105 和 5、5、3、15，即三个分子和共同分母。get_isotropy_filename_ 在 0x48c97e 附近比较前三个整数字段，在 0x48c998 附近检查分母。等值约分输入使用原来的槽位。ISOPWD 的显式目录也经文件访问记录验证。[缓存文件](../process/iso/witness/cache_files) · [更换参数时的文件访问](../process/iso/witness/b_cold/files.txt) · [等值分数对照](../process/iso/witness/a_equivalent/files.txt)

## 平移格的独立复核

设 k 用母相倒易原胞基底的分数坐标表示，平移 \(t\) 用原胞的整数坐标表示。对同一 k 的平移只改变相位 \(e^{2\pi i k\cdot t}\)，保持相位的条件为 \(k\cdot t\in\mathbb Z\)。指数中若使用相反符号，得到同一个核。取分母的最小公倍数 \(D\)，令整数行向量 \(n=Dk\)。同态 \(t\mapsto n\cdot t\bmod D\) 的像由三个分量在 \(\mathbb Z/D\mathbb Z\) 中生成，因此核的指数为 \(D/\gcd(D,n_1,n_2,n_3)\)。

把原生输出的三个基向量作为列。每列的余数为零保证生成格包含于相位核，行列式绝对值等于核的指数则保证两格相等。两次通用 k 见证的两行子群都满足此判据，指数分别为 **105** 和 **15**。同时验证了两个反例，一个所有向量都满足相位条件但指数过大，另一个指数正确但含有不保持相位的向量。该核查使用精确整数和有理数，无浮点容差。适用范围为单个有理 k 及给定原胞整数基底，多 k 的共同平移格与非原胞列向量需要独立处理。[核验程序](phase_lattice.py) · [两组证书与两个反例](../process/iso/witness/findings.json)

用以下命令核验第二组 k 的一份返回基底。

~~~sh
python3 results/phase_lattice.py -- 1/3,1/3,1/5 0,0,5 2,1,0 -1,1,0
~~~

## 证据边界

归档中的伪代码保留 Ghidra 对类型、局部变量、控制流和函数边界的推断。运行结论限于列出的原生见证。FINDSYM 的 find_symmetry5_ 和 COMSUBS 的 MAIN__ 仍有类型传播告警。完整 Fortran 源码、所有间接控制流、所有晶体学求解分支及其通用正确性仍待独立确认。Ghidra 无法生成 p-code 的一个 FMA4 地址由 Rizin 和 GNU objdump 读到了相同的五条指令字节，续查的语义补证另见 FMA4 的过程记录。该观测没有执行 FMA4 路径。[Rizin 证据](../process/static/iso/rizin-fma4.json) · [GNU 汇编](../process/static/iso/objdump-fma4.txt)

## 原始 Fortran 代码

官方 ZIP 的 25 个成员均已核对。五个 ELF 含符号表，iso 可定位 228 个 Fortran 文件符号及部分路径或行号诊断，发行包未找到 .f、.f90 等 Fortran 正文、源码嵌入节或独立调试伴随文件。本轮伪代码从机器指令和控制流生成，运行探针用来独立核对选定路径。原始文本的直接读取依赖同版源码文件或实际包含正文的嵌入节。[源码核查](../process/followup/source/README.md) · [BYU Linux 发行说明](https://iso.byu.edu/isolinux.php) · [DWARF 的可选源码字段](https://dwarfstd.org/issues/180201.1.html)

[本轮过程、复现命令与指纹](../process/README.md) · [上一轮核验确定的核心成果](prior/README.md)
