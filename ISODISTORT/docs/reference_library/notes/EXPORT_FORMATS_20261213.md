# ISODISTORT 四种导出文件的读取与交叉核对

**范围。** 实测来自 2026-12-13 三份母相的正式存档。三维 3,412 组每组四个主文件，另有 12 组单调制超空间结果每组三个主文件，共 13,684 个。HTML 配套资源不算独立格式。字段名及逐项出现次数见[机器清单](../audit/format_inventory_20261213.json)，它是本批次的观测结果。样本中的 CIF 标注 ISODISTORT 6.12.2，IsoVIZ 声明 6.12。版本变动、非零磁矩、转动、占位调制及更高内维数须另验。

|角色|官网存档|本地当前输出|内容单位|
|---|---|---|---|
|结构与稀疏模式矩阵|`subgroup.cif`|同名|Å、度、分数坐标、无量纲应变|
|交互状态|`data.isoviz`|同名|晶轴 Å，晶胞角弧度，位移列为每 Å 的分数变化|
|完整详情|`ISODISTORT_ complete modes details.html`|`Complete modes details.html`|原始模式列、归一化因子、幅度和最大位移|
|精修结构段|`topas.str`|同名|Å、度、分数坐标，公式中含归一化系数|

比较首先固定母相哈希、方法和输入，然后核对 IR、OPD、参数、基、原点、$s,i$ 与完整操作。若行基满足 $B_l=U B_o$，局部行坐标到参考坐标为 $x_o=x_l U+(p_l-p_o)B_o^{-1}$。须验证 $U$ 整数幺模、操作共轭和轨道一一映射。向量只乘 $U$。目录名、文件大小或晶格常数相似都不足以证明同一候选。以下内容从本地只读比较器、归档和 [Help](https://landau3.byu.edu/isodistorthelp.php) 交叉整理，不把官网输出当作本地计算参数。

## 1　CIF

1. 使用 CIF 词法读取 `data_isodistort-output`。保留开头 `#` 注释中的母相、Wyckoff、候选描述和选择参数，标签大小写不敏感。`loop_` 后按列数分行，尊重引号、分号文本和标准不确定度。`?` 与 `.` 保持未知或不适用，不能按零处理。拒绝截断行、重复 ID、非有限数及尺寸不合的矩阵。基础语法参见 [IUCr CIF 1.1](https://www.iucr.org/resources/cif/spec/version1.1)。
2. `_cell_length_{a,b,c}`、`_cell_angle_{alpha,beta,gamma}` 和 `_cell_volume` 描述最终子胞，`_iso_parentcell_…` 为母胞。核正定度量及体积。`_symmetry_space_group_name_H-M`、`_symmetry_Int_Tables_number`、`_space_group.reference_setting`、`_space_group.transform_Pp_abc` 描述当前 setting。`_iso_parent-to-child.transform_Pp_abc` 另记母子关系，两种变换不能互换。
3. `_space_group_symop_id` 和 `_space_group_symop_operation_xyz` 配对。按有理仿射式解析，逐步检查单位元、乘法、逆及心化平移。`_atom_type_symbol` 声明物种。`_atom_site_` 表由 `label` 标识不对称单元，列含 `type_symbol`、`symmetry_multiplicity`、`Wyckoff_symbol`、`fract_x/y/z`、`occupancy` 和 `fract_symmform`。应用操作、按周期去重并核对重数后才是完整晶胞。
4. 以 `_iso_displacivemode_number` 得列数。`_iso_displacivemode_{ID,label,value}` 给列键、物理标签和 $A_s$，`_iso_displacivemodenorm_{ID,value}` 给 $f$。`_iso_deltacoordinate_{ID,label,value}` 给自由行。`_iso_displacivemodematrix_{row,col,value}` 为从 1 起算的稀疏三元组，未列项为零。按键组矩阵 $D$，复算 $\delta=D\,\mathrm{diag}(f)A_s$。`_iso_coordinate_{label,formula}` 是参考坐标加自由行的仿射关系，允许负号、系数和相关行。表达式只按受限语法解析。坐标的常数项与位移不可加两次。
5. `_iso_strainmode_number`、`_iso_strainmode_{ID,label,value}`、`_iso_strainmodenorm_{ID,value}`、`_iso_strain_{ID,label,value}`、`_iso_strainmodematrix_{row,col,value}` 形成第二套键。原始六分量按 $E_{11}, E_{22}, E_{33},2E_{23},2E_{13},2E_{12}$ 排列。此处 CIF 的矩阵乘原始幅度直接给打印的应变行。应用晶格时本地用每列乘该列归一化因子得到单位张量，再构造 $B(I+E)P$。非零应变须另核对晶格及所用应变定义。
6. 全部三维样本的 `_iso_magneticmode_number`、`_iso_rotationalmode_number`、`_iso_occupancymode_number` 均为零。3,400 组有位移表，另 12 组位移数为零，无相应的坐标、delta、位移模矩阵和 norm 表，仍有应变。不可因空位移表判为漏件。

## 2　IsoVIZ

按行读取，`#` 引入说明，`!` 开始命名区块，值可在该行或后续行。保留带空格的引号字符串，允许空行。优先按区块名和关联行数识别边界，警告未知块。实测的 37 种三维区块如下。

|区块|载荷及约束|
|---|---|
|`isoversion`、`atommaxradius`、`angstromspermagneton`、`angstromsperradian`、`defaultuiso`、`maxbondlength`、`minbondlength`、`appletwidth`、`numberOfModulations`|版本、显示比例、默认热参数、成键显示区间、画布宽度、调制数。显示比例不能回填物理幅度|
|`parent_space_group_` 与 `child_space_group_`|各接 `number`、`name_short`、`name`、`Hall_symbol`。分别读取编号、短名、全名及含 setting 的标记|
|`parentcell`、`parentorigin`、`parentbasis`、`conv2primparentbasis`、`conv2primchildbasis`|6 个晶格量、原点 3 元组、三个 3×3 基矩阵。核对与 CIF 等价的换基及弧度转换|
|`convchildspacegroupops`、`convchildcenteringvecs`、`convparentspacegroupops`、`convparentcenteringvecs`|每个代表为一行 16 数的 4×4 仿射矩阵，每个心化向量单列三分量。组合后核实操作全集|
|`atomtypelist`、`atomsubtypelist`、`atomcoordlist`|依次读母类型号、标签、元素，母类型号、子类型号、子标签，及母类型号、类型、图像编号和 xyz。三元键用于图像关联|
|`atomsinunitcell`、`atomocclist`、`atommaglist`、`atomrotlist`|依坐标行顺序分别给胞内标志、占位、磁矩三元组、转角三元组。边界显示副本可能很多，不能全数计入。以 4310 的 GM1+ 示例，选中 34 行，覆盖整个 I 惯用胞。尽管说明含 primitive，仍须对照 CIF 实际重数|
|`bondlist`、`irreplist`|六个整数给两端三元键，另有 IR 编号与标签表。均须可解析到现有对象|
|`strainmodelist`|头行为模式编号、幅度、显示上限、IR 号、短标签。下一行为六个已归一分量|
|`displacivemodelist`|头行为母类型号、模式号、幅度、上限、IR 号、短标签。只消耗该母类型在 `atomcoordlist` 中的各图像行，每行三数。随后按胞内标志过滤，补齐其余类型的零向量。仅 3,400 组有该块|

## 3　完整模式详情 HTML

先按文档编码解码，定位标题和唯一有效的 `pre` 内容，去排版标签、保留换行并解码实体。脚本、样式、扩展浮层和浏览器的同名附件目录不得执行或作为数值。网页保存时可能给标签加入下划线、空格或重复后缀。按内容身份选择，多个匹配必须报告歧义。

- `Parent structure` 和 `Subgroup details` 给母胞、位点以及嵌入。`Undistorted superstructure` 与 `Distorted superstructure` 分列参考及结果。对位移向量应使用前者晶格。官网结构行可为带 Wyckoff 标签的代表，本地报告列完整站点，比较前须转换到同一原子集合。
- `Displacive mode definitions` 的模式头以 `normfactor =` 结束，标签包含母群、波矢、IR、方向、母位点、Wyckoff 字母、`dsp`、点群表示及拷贝。后跟可选站点名与 $x,y,z,dx,dy,dz$。空标签续行沿用上一个站点，同物种不同轨道不能混并。未列零行须按坐标和轨道补全。
- `Displacive mode amplitudes` 的每行以短标签关联 $A_s,A_p,d_{\max}$。令 $v_j$ 为分数列，$L$ 为未应变子胞行基，$m$ 为心化重数。全惯用胞列满足 $f^{-2}=\sum_j\|v_j L\|^2/m$，$A_p=A_s/\sqrt{s}$，$d_{\max}=|A_s|f\max_j\|v_j L\|$。三个幅度量以 Å 表示，$f$ 为 Å⁻¹。不得重复乘归一化因子。
- `Parent-cell strain mode definitions` 与 `Parent-cell strain mode amplitudes` 按头、6 个原始分量、幅度行读取。零位移样本仅需应变段。本地详情由本地数据渲染，转义所有动态文本，保留更多有效位，旧版 TXT 只作历史材料读取。

## 4　TOPAS STR

首部 `str`、`space_group`、`a b c al be ga` 和 `scale` 声明结构。保留单引号后的设置变换、全名和分节信息。仅按语法解析，不运行宏或外部命令。本批次文件有下列五个分节，空节也可能合法。

1. `mode definitions` 按 `prm` 声明模式幅度、初值、min/max 与注释标签。`!` 等修饰符不是变量名。上下界属于精修参数范围，不能解释成热力学极限。
2. `mode-amplitude to delta transformation` 解析 $d_i=\sum_j c_{ij}a_j$。系数已经吸收 $f_j$。解析带符号的和、积、分式、括号及显式常数，拒绝未定义引用、循环或不支持的非线性式。
3. `distorted parameters` 将参考坐标同 delta 相加，并声明占位等参数。公式终止符后可能附显示值，不能把该值当成第二条方程。
4. `mode-dependent sites` 以 `site` 为键读取坐标、元素、占位和其余站点属性。按空间群展开。两侧不对称单元代表不同，应先分别与各自的完整胞核对，再核对两侧的完整胞及上下界。
5. `difference restraints for interconnected rigid bodies` 读作约束段。未给约束或峰形时，只能评估结构段，不能据此宣称可直接完成精修。

## 5　超空间与失败判据

12 组超空间结果为 `nmod=1`，本批没有 STR。CIF 含 78 个标签，`_cell_modulation_dimension` 规定维数。`_space_group_ssg_…`、`_space_group_ssg_transforms.…` 与 `_space_group_symop_ssg_…` 给超群标识、变换及操作，代替三维的六个标记。先依 `_cell_wave_vector_seq_id` 及 xyz 构造波矢表，再取 `_atom_site_Fourier_wave_vector_…` 的序号、坐标与整数 q1 系数。`_atom_site_displace_Fourier_…` 以站点、轴、波号关联正余弦参数及对称形式。相位原点和正负频必须同时转换。IsoVIZ 观测到 33 块，缺少两种三维操作表及两种心化表。不能用三维群号代填。

严格检查依次验证来源哈希和身份、语法和基数、晶格与原子映射、单位与数值、原点和重复拷贝的等价性。打印舍入仅作独立误差分析。残差超限、无法配对、缺少方程或证据不足须逐项记录。当前工具未运行 VESTA、IsoVIZ 或 TOPAS 的原生 GUI 验收。
