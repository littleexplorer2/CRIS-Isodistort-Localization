# ISO 标准群型识别验证

本次在 Ubuntu WSL2 原生目录续接上一阶段的 Fortran 源码与 11 份冻结输入。GNU Fortran 15.2.0 的检查及优化构建分别运行，结果逐字节一致。原版参考为 ISO 9.6.1 的 Linux ELF。

## 结果

- **11/11 组输入，24/24 个子群类匹配。** 重建和 ELF 的国际空间群编号一致，涵盖 1、2、6、8、12、38、83、99、148、160、221。双方报告的 24 对基底与原点均各自通过标准 Hall 操作集的精确回代。换算后完整中心化平移格与全部仿射陪集相等。
- **19 个子群在同一母相坐标中直接相等，5 个经母群操作共轭相等。** 17 项的基变换写法不同，其中 1 项的原点写法也不同。比较记录保存每个 S、p、D、δ，使两套坐标能精确互换。
- **7 组无效输入均被拒绝。** 两种构建都以错误退出且未输出查询结果。
- **精确反例通过。** Fortran 区分 P2 与 P2₁、Pm 与 Pc，覆盖螺旋轴移原点、系数为 2 的剪切基、合法半格原点、左右手基、秩亏与不相容同余。独立比较器拒绝同号但不同的反演陪集、相反的原点、错误中心化、左手基，以及原版显示的非反演中心。合法的不同右手基与等效原点也通过。[Fortran 检验输出](setting-unit-tests.log) · [全部逐项证书和反例](setting-comparison.json)

极矢量 Γ 查询中的 Pm（6）是直接相等的实例。双方选择的 b 轴相同，a、c 同时反号，标准坐标的换算矩阵是 diag(−1,1,−1)，偏移为零。Cm（8）是母群共轭的例子，需要先用母相的带符号置换将两组镜面操作对齐，中心化平移也在核对范围内。

对于 P−1、k = (1/4,1/6,1/8)，两边各得到两行 P−1（2）。其中一行重建原点为 (−1/2,1/2,1/2)，ELF 为 (0,3/2,1/2)，母群平移 (0,1,1) 将对应反演陪集对齐。两行 P−1 的反演平移奇偶不同，两类分别匹配且没有互相并类。[对应坐标、基、原点及完整映射](setting-comparison.json)

## 输入、执行和隔离

本次使用上一阶段已登记的 P1/P−1 的 Γ 与有理通用 k、Pm−3m 的三个 Γ 入口，沿用原始命令文件的 SHA-256。母相、表示和 k 属于输入。输出的群号、基、原点、共轭或相位类均由 Fortran 独立求出。[输入清单](input-sha256.txt) · [同输入命令](inputs) · [拒绝用例](controls)

香港时间 2026-12-08 13:20:20 冻结候选源码、两份可执行文件、输入、Hall 数据和实际输出。原版在 13:20:36 开始于独立目录读取相同字节的输入。其 ELF SHA-256 是 242b2c6ef93b00007d580eef27a4540018d94467e52e9a0cb81c4c835b37ddc8。两阶段的记录互相绑定，原版数据库目录的文件内容前后指纹一致。[候选冻结](run/candidate-freeze.json) · [ELF 参考冻结](run/reference-freeze.json)

候选每次只收到 stdin 的命令字节。文件访问追踪仅观察到 Fortran/C 运行库及动态加载器的系统文件，没有打开数据表文件、原始 ELF 或其输出。标准操作来自已编入源码的正式通用 Hall 数据。参考在独立进程和目录使用自己的数据库，缓存若生成也保存在参考侧。[候选输入输出及文件访问](run/candidate) · [ELF 原始输入输出及文件访问](run/reference) · [依赖与编译记录](compiler-check.txt) · [动态依赖](compiler-runtime-link.txt)

从 Spglib v2.7.0 的固定版本重新导出得到 230 个 Hall 设置和 4,425 条含中心化的标准操作。再次导出的 Fortran 表与验证 JSON 均逐字节相同。数据源的分数转整数核查为小于 10⁻¹⁰，程序和比较器的群操作、格包含、体积比、基底与原点都在精确整数/有理数上校验。比较器的两侧证书与母群群作用检查见推导。[数据重导实测](catalogue-reproduction.txt) · [数据库包和版本](catalogue-packages.txt) · [理论、约定和不变量](THEORY.md) · [采用的 WSL 逆向证据](REA_EVIDENCE.md)

## 复现

在 WSL 中进入重建根目录。对既有归档重放比较不启动原始程序。最后一条命令要求输出路径尚不存在。

~~~sh
rebuild="$(pwd)"
phase="$rebuild/验证/标准群型"
source="$rebuild/源码"
work="$(mktemp -d)"
python3 -B "$phase/compare_standard.py" "$phase" "$source" "$phase/run" "$work/replay.json"
cmp "$phase/setting-comparison.json" "$work/replay.json"
~~~

若要重新生成同输入证据，设 ISO_DISTRIBUTION 为含原版 iso 与其数据库的目录，并使用 WSL 的 gfortran、Python 3 和 strace。运行器先执行自编译产物，然后才执行原版。

~~~sh
setup="$work/fresh-inputs"
mkdir "$setup"
cp -R "$phase/inputs" "$phase/controls" "$setup/"
cp "$phase/input-sha256.txt" "$phase/hall-catalogue.json" "$setup/"
gfortran --version > "$setup/compiler-check.txt"
FC=gfortran bash "$source/build.sh" "$work/checked" checked > "$setup/checked-build.txt" 2>&1
FC=gfortran bash "$source/build.sh" "$work/release" release > "$setup/optimized-build.txt" 2>&1
python3 -B "$rebuild/验证/run_cases.py" candidate "$setup" "$source" \
  "$work/checked/iso_subgroup" "$work/release/iso_subgroup" "$work/run" "$work/candidate"
python3 -B "$rebuild/验证/run_cases.py" reference "$ISO_DISTRIBUTION" "$work/run" "$work/elf"
python3 -B "$phase/compare_standard.py" "$setup" "$source" "$work/run" "$work/fresh-comparison.json"
~~~

本次结论适用于现有三个母相和列出的表示。Hall 表包含全部 230 个国际号，实际同 ELF 对照覆盖其中 11 个。基底搜索限定在现有原始平移基上的整数系数范围内。比较器核验本阶段固定的 Hall 约定，若后续原版输出采用表中未选的另一个正式 Hall 设置，会保留已证实的母相映射并把其标准设置标为待定。源码和结果的 Windows 归档可用目录级指纹复查。[使用和支持范围](../../源码/README.md) · [复核记录](REVIEW.md) · [归档 SHA-256](../SHA256SUMS)
