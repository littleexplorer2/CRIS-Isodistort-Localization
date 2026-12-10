# Method 1/2 科学算法修复与复杂度优化的数学合同与证明

本文件是本项目针对 Method 1/2 科学缺陷修复、群论完备性证明与计算复杂度优化的可审查推导，不替代外部文献完整证明，也不构成未测试分支或非公度超空间路径的全域认证。外部文献条目与实际审读范围以 `../sources.json` 为准。

---

## 1. 空间群物理不可约表示（PIR）维数上界

- **对应模块**：`ISODISTORT/backend/utils/text_parser.py` (`parse_irrep_table`)
- **理论依据**：[Stokes2013] (*Acta Cryst.* A69, 388–395)；有限群诱导表示定理（Mackey/Clifford 理论）。
- **命题**：设 $G$ 为任一三维晶体学空间群，其点群 $P = G / T_P$ 满足 $|P| \le 48$（最大为立方全对称群 $O_h = m\bar{3}m$，$|O_h| = 48$）。对任一波矢 $\mathbf{k}$，设其小群商 $P_{\mathbf{k}} = G_{\mathbf{k}} / T_P$，星臂数 $s = |\text{star}(\mathbf{k})| = [P : P_{\mathbf{k}}]$，小群射影不可约表示复维数为 $d_{\mathbf{k}}$。由诱导表示维数公式：
  $$\dim_{\mathbb{C}} D^{(\mathbf{k}, \alpha)} = s \cdot d_{\mathbf{k}} = \frac{|P|}{|P_{\mathbf{k}}|} d_{\mathbf{k}}$$
  因有限群不可约表示满足 $d_{\mathbf{k}}^2 \le |P_{\mathbf{k}}|$（从而 $d_{\mathbf{k}} \le |P_{\mathbf{k}}|$），故
  $$\dim_{\mathbb{C}} D^{(\mathbf{k}, \alpha)} \le |P| \le 48.$$
  当 $(\mathbf{k}, \alpha)$ 与其复共轭不等价（Herring 判据第二/三类，即时间反演/实化加倍为物理不可约表示 PIR）时：
  - 若 $-\mathbf{k} \notin \text{star}(\mathbf{k})$，则 $-\mathbf{k}$ 与 $+\mathbf{k}$ 共同构成含 $2s \le |P|$ 条星臂的实表示，故实维数仍满足 $\dim_{\mathbb{R}} \le |P| \le 48$；
  - 若引入含时间反演的磁/Kramers 加倍，上界扩展至 $2|P| \le 96$。
- **最小反例（原缺陷）**：四方群 $I4/mmm$（SG 139，$|P|=16$）的一般点 $GP = (a, b, g)$ 满足 $P_{\mathbf{k}} = \{E\}$，$s = 16$，$d_{\mathbf{k}} = 1$，故 `GP1` 的实维数 $\dim = 16$。旧代码 `parse_irrep_table` 硬编码 `1 <= dim <= 12`，静默丢弃了所有 $\dim \in (12, 48]$ 的表示（如四方 `GP1` 16D、六方 `GP1` 24D、立方 `GP1` 48D），导致 `EuAl4 GP(1/4,1/2,1/4)` 返回 0/213 个候选子群。
- **实现合同**：将合法维数窗口更新为 `1 <= dim <= 96`，覆盖全部 230 空间群的复/实/时间反演加倍表示；不引入材料特例。

---

## 2. Method 2 活性表示筛选：位移（SMODES）+ $\Gamma$ 均匀应变（对称二阶张量）并集

- **对应模块**：`ISODISTORT/application/session/core_api.py` (`list_subgroups_at_kpoint`, `_filter_subgroups_for_search`, `_keep_strain_only_irrep`)
- **理论依据**：[Campbell2006] (*J. Appl. Cryst.* 39, 607–614)；[Stokes1991] (*Phys. Rev. B* 43, 11010)；[ITD] 应变张量对称性。
- **命题**：在仅启用 `["strain", "displacive"]` 时，一个母相不可约表示 $\Gamma_\alpha$ 能在晶格上产生非零自由度当且仅当它出现在位移机械表示或均匀应变表示中：
  $$\Gamma_{\text{active}}(\mathbf{k}) = \Gamma_{\text{disp}}(\mathbf{k}) \cup \begin{cases} \Gamma_{\text{strain}}(\Gamma), & \mathbf{k} \equiv \mathbf{0} \pmod{\Lambda_P^*}, \\ \varnothing, & \mathbf{k} \not\equiv \mathbf{0} \pmod{\Lambda_P^*}. \end{cases}$$
  其中均匀应变 $\boldsymbol{\varepsilon} \in \text{Sym}^2(\mathbb{R}^3)$ 是宏观 $\mathbf{k}=\mathbf{0}$ 的 6 维极对称张量表示（$[\text{Sym}^2 V]$），不依赖原子 Wyckoff 占据；位移表示 $\Gamma_{\text{disp}}(\mathbf{k})$ 由 `smodes` 按真实 Wyckoff 位点直接计算。磁不可约表示 `m*` 属于时间反演奇的轴矢量表示，未选择 `magnetic` 时不得进入候选集。
- **最小反例（原缺陷）**：`NdNiO2`（$P4/mmm$，SG 123，原子位于 `1a`, `1d`, `2f` 三个反演中心）在 $\mathbf{k}=\Gamma$ 无偶宇称位移自由度，仅有 `GM3-`, `GM5-` 奇宇称位移；但偶宇称表示 `GM1+`, `GM2+`, `GM3+`, `GM4+`, `GM5+` 承载全部 6 个均匀应变分量。旧 `_filter_subgroups_for_search` 忽略了 $\Gamma$ 应变活性，丢弃了 `NdNiO2 Method 2 / GM` 的 6/11 个正式候选子群。
- **实现合同**：
  1. 在调用 `iso` 枚举子群前先排除未请求的磁表示 `m*`，并以单次 `smodes` 批量查询筛选非 $\Gamma$ 的非活性位移表示；
  2. 在 $\mathbf{k}=\Gamma$ 合并位移活性表示与精确 $\Gamma$ 均匀应变表示（`_keep_strain_only_irrep`）；
  3. 仅依赖输入母相空间群、Wyckoff 位置与用户选择的 `distortion_types`，不读任何官网答案。

---

## 3. 母相原始平移群 $T_P / T_H$ 轨道闭包与多臂驻波完备性

- **对应模块**：`ISODISTORT/backend/method2/superspace.py` (`_parent_primitive_shift_perms`, `_translation_orbit_partners`, `compute_parametric_modes`)
- **理论依据**：有限群正则表示与正规子群不变性；[Stokes1991]；[SmodesManual]。
- **定理（$T_P$-轨道闭包完备性与无混叠性）**：设 $G$ 为母相空间群，$T_P = \langle \mathbf{p}_1, \mathbf{p}_2, \mathbf{p}_3 \rangle \triangleleft G$ 为母相原始平移格，$T_H \subseteq T_P$ 为有限指数子群平移格（$[T_P : T_H] = Z < \infty$）。对任一母相 Wyckoff 轨道 $W$ 与不可约表示同型分量 $V^{(\mathbf{k}, \alpha)}_W$：
  1. **不变性（无跨轨道/跨表示混叠）**：因 $T_P \triangleleft G$，每个 $D(\mathbf{t})$（$\mathbf{t} \in T_P$）均保持 $W$ 与 $V^{(\mathbf{k}, \alpha)}_W$ 不变。
  2. **完备性**：令 $\pi_1, \pi_2, \pi_3$ 为 $\mathbf{p}_1, \mathbf{p}_2, \mathbf{p}_3$ 在子胞原子集上的置换矩阵。对任一 `smodes` 种子矢量 $\mathbf{u} \in V^{(\mathbf{k}, \alpha)}_W$，以 $\{\pi_1, \pi_2, \pi_3\}$ 迭代广度优先搜索（BFS）并用笛卡尔 Gram–Schmidt 判秩直至收敛，所得线性空间 $U$ 满足 $D(\mathbf{p}_r)(U) = U$（$r=1,2,3$），故 $U = \text{span}\{D(\mathbf{t})\mathbf{u} : \mathbf{t} \in T_P\}$。
- **最小反例（原缺陷）**：`EuAl4`（$I4/mmm$，体心平移 $\mathbf{t}_I = (\frac{1}{2}, \frac{1}{2}, \frac{1}{2})$）在 `C(1/4, 1/2, 0)`、`C1_C1`（SG 38，`Amm2`，`size=8`）下，两星臂 $\mathbf{k}_1 = (\frac{1}{4}, \frac{1}{2}, 0)$ 与 $\mathbf{k}_2 = (-\frac{1}{4}, \frac{1}{2}, 0)$ 满足 $\mathbf{k}_1 + \mathbf{k}_2 = (0, 1, 0) \notin \Lambda_I^*$（因 $h+k+l=1$ 为奇数）。`smodes` 输出的实驻波 $\frac{1}{2}[\cos(2\pi \mathbf{k}_1\cdot\mathbf{R}) + \cos(2\pi \mathbf{k}_2\cdot\mathbf{R})]$ 在体心子格 $\mathbf{R} \in (\frac{1}{2},\frac{1}{2},\frac{1}{2}) + \mathbb{Z}^3$ 上恒为零。旧代码仅做单一四分之一周期平移 $2\mathbf{g} = (-1, 1, 1) \in \mathbb{Z}^3$，始终停留在整格子格，丢失全部体心子格自由度，使 `Eu(2a)` 仅得 2 模而非 4 模（总计 26 模而非 34 模）。应用 $T_P$ 三生成元 BFS 闭包后，单步平移 $\mathbf{g} = (-\frac{1}{2}, \frac{1}{2}, \frac{1}{2})$ 精确映射到体心子格，完整恢复全部 34 个子群不变位移模，并与 `iso` 微观规范基的主角残差为 0。
- **容差与适用条件**：原子平移置换匹配使用笛卡尔阈值 `1e-2 Å` 并验证双射；线性无关判据为相对笛卡尔范数阈值 `1e-5`；维度上界取 `degeneracy = dim(IR)`。适用于一切公度有限指数子格 $T_H \subseteq T_P$。

---

## 4. 耦合参数 $k$ 次谐波的规范化与正规化子反相畴消歧

- **对应模块**：`ISODISTORT/backend/wrappers/iso_wrapper.py` (`_direction_transport_for_invariant`)
- **理论依据**：[Stokes1985] (*Phys. Rev. B* 31, 7462)；[Stokes2016] (*J. Appl. Cryst.* 49, 1849)；正规化子商群 $N_G(H) / H$ 对不变方向子空间的作用。
- **推导**：
  1. 当主波矢 $\mathbf{k}$ 为参数 $k$ 点（如 `SM(1/3,0,0)`、`Q(1/2,1/3,0)`、`W(1/2,0,1/3)`），其二次谐波 $2\mathbf{k}$ 仍落在参数 $k$ 线/面（`SM(2/3,0,0)`、`LD(0,0,2/3)`），对应的本地 `i*.iso` 子群表默认未随 `ISODATA` 分发，需按 `generate_if_missing=True` 触发 `iso` 本地生成（`CRIS_REA` 逆向与只读 `chmod 555 ISODATA` 实测证实 `iso` 仅向工作目录 `cwd` 写入 `i*.iso`，绝不修改只读 `ISODATA`）。
  2. 设某耦合不可约表示在给定嵌入下的不变方向子空间为 $V \subseteq \mathbb{R}^d$，对应各向同性子群 $H$。正规化子 $N_G(H) / H$ 在 $V$ 上可包含反演元素 $-I$，把同一 OPD 符号下的方向 $+\mathbf{v}$ 映射到反相畴 $-\mathbf{v}$（如 `EuAl4 W1_P2` 的 `LD3 P2@2 = (a,-0.577a)` 与 `P2@5 = (-a,0.577a)`，`EuAl4 Q1_P2` 的 `SM2 P3@3` 与 `P3@8`）。它们对应**完全相同的子群 $H$ 与完全相同的线性子空间 $V$**。
- **实现合同**：仅当所有匹配候选共享同一 `opd_symbol`（同属 $N_G(H)/H$ 轨道）时，优先选择符号/方向与 `invariant.direction_raw` 精确一致的畴，其次取最小 `domain_number`；若出现两个**不同** `opd_symbol`，继续 fail-closed 抛出 `ValueError`。

---

## 5. 精确整数 Hermite 标准型（HNF）子格规范化与 $O(N|G|)$ 轨道去重

- **对应模块**：`ISODISTORT/backend/utils/lattice.py` (`integer_row_hnf`, `canonical_lattice_hnf`, `canonical_orbit_hnf`, `translation_lattice_from_cosets`), `ISODISTORT/application/session/core_api.py` (`_distinct_lattices`)
- **理论依据**：H. Cohen (1993), *A Course in Computational Algebraic Number Theory* (Springer GTM 138, Section 2.4, Hermite Normal Form 唯一性定理)；[ITA1]。
- **定理**：对任意满秩整矩阵 $A \in \mathbb{Z}^{m \times 3}$（$\text{rank}(A)=3$），存在唯一的 $3 \times 3$ 上三角整矩阵 $H = (h_{ij})$ 满足 $h_{ii} > 0$ 且 $0 \le h_{ij} < h_{jj}$（$i < j$），使得 $H$ 的行张成与 $A$ 相同的 $\mathbb{Z}$-格 $\Lambda = \mathbb{Z}^m A = \mathbb{Z}^3 H$。两个有理满秩子格 $B_1, B_2 \in \text{GL}(3, \mathbb{Q})$ 定义相同格（即 $B_1 B_2^{-1} \in \text{GL}(3, \mathbb{Z})$）当且仅当缩放至最小公分母 $D$ 后的 HNF 规范对 $(D, \text{HNF}(D B_1)) = (D, \text{HNF}(D B_2))$。进一步，在母相点群 $P$ 作用下，子格轨道 $\{B R^\top : R \in P\}$ 的规范指纹为 $\min_{R \in P} \text{HNF}_{\text{canon}}(B R^\top)$。
- **复杂度改进**：
  - `translation_lattice_from_cosets`：由原 $O((27m)^3)$ 暴力三元组枚举降至 $O(m)$ 精确行 HNF（无任何截断或启发式猜测）。
  - `_distinct_lattices`：由原 $O(N^2 |P|)$ 两两有理矩阵求逆降至 $O(N |P|)$ 精确哈希查表。

---

## 6. 精确整数 Seitz 群闭包与算子范数最近格点定理

- **对应模块**：`ISODISTORT/backend/export/cif_displacive_model.py` (`canonicalize_emitted_seitz`), `ISODISTORT/backend/method2/distortion_mapper.py`, `ISODISTORT/backend/export/displacive_export.py`, `ISODISTORT/application/session/core_api.py` (`_exact_displacive_child`)
- **理论依据**：Seitz 群合成律 $(R_1, \mathbf{t}_1)(R_2, \mathbf{t}_2) = (R_1 R_2, R_1 \mathbf{t}_2 + \mathbf{t}_1 \pmod 1)$（[ITA]）；欧氏算子范数不等式。
- **定理 1（精确整数 Seitz 闭包）**：设所有 Seitz 操作满足 $R_i \in \text{GL}(3, \mathbb{Z})$ 且 $\mathbf{t}_i \in \frac{1}{D}\mathbb{Z}^3$（$D = \text{lcm}_i(\text{den}(\mathbf{t}_i))$，对全部 230 空间群 $D \mid 24$）。记整数平移 $\tilde{\mathbf{t}}_i = D \mathbf{t}_i \bmod D \in \{0,\dots,D-1\}^3$，则 $(R_i R_j, (R_i \tilde{\mathbf{t}}_j + \tilde{\mathbf{t}}_i) \bmod D)$ 与有理数模 1 合成**代数恒等**，可在 64 位整数张量上一次性精确验证 $|G|^2$ 对闭包（避免 $O(|G|^2)$ 次 Python `Fraction` 分配）。
- **定理 2（算子范数最近格点唯一性证书）**：设晶格行矩阵 $L \in \text{GL}(3, \mathbb{R})$，分数坐标差 $\boldsymbol{\delta} \in \mathbb{R}^3$。若存在整向量 $\mathbf{n} \in \mathbb{Z}^3$ 满足 $\|(\boldsymbol{\delta} - \mathbf{n}) L\|_2 \le \epsilon$ 且 $\epsilon \|L^{-1}\|_2 < \frac{1}{2}$（实现取安全裕度 $0.45$），则对任意分量 $k \in \{1,2,3\}$ 有
  $$|\delta_k - n_k| \le \|\boldsymbol{\delta} - \mathbf{n}\|_2 \le \|(\boldsymbol{\delta} - \mathbf{n}) L\|_2 \|L^{-1}\|_2 \le \epsilon \|L^{-1}\|_2 < 0.45 < \frac{1}{2},$$
  因此 $\mathbf{n} = \text{round}(\boldsymbol{\delta})$ 是**唯一**满足 $\|(\boldsymbol{\delta} - \mathbf{n}) L\|_2 \le \epsilon$ 的整数格向量。不满足 $\epsilon \|L^{-1}\|_2 < 0.45$ 的极端倾斜胞自动回退至 `pymatgen.Lattice.get_distance_and_image` 精确搜索，绝不牺牲斜晶格正确性。
- **理性相位模整化**：在 `distortion_mapper.py` 与 `superspace.py` 中，对任意有理波矢 $\mathbf{k}$ 与整向量 $\mathbf{n}$，$\mathbf{n} \cdot (B_P \mathbf{k}) \in \mathbb{Z}$ 与精确整数同余 $(\mathbf{n} \cdot \text{num}) \equiv 0 \pmod{\text{den}}$ 完全等价。

---

## 7. `spglib` 空间群快速前置检查与非公度超空间边界说明

- **快速前置检查（`ISODISTORT/backend/export/isodistort_cif.py`）**：零幅值子群结构在几何上仍具母相更高对称性（如 `NdNiO2 M2+_P1` 母相 SG 123、目标子群 SG 127）。向 `spglib.get_symmetry_dataset` 直接传入不匹配的 `hall_number` 会触发 `spglib` 内部容差折半重试循环（单次约 6.3 s，4 格式重复达 25.5 s）并最终返回 `None`。先以 `spglib.get_spacegroup`（< 1 ms）核对实际空间群号，不匹配时立即可判定该 `hall_number` 必返回 `None`；匹配时再按原合同调用 `get_symmetry_dataset(..., hall_number=hall_number)`，结果完全一致。
- **能力边界说明**：`CRIS_download/official_output/EuAl4 Parent.cif/官网/超空间/Method2/LD_g1-6/nmod1` 包含 12 个 $(3+1)$ 维非公度超空间群（SSG）候选（如 `LD1_P_SSG139.1.21.1`）。当前 `ISODISTORT` 的 `nmod >= 1` 实现限定在**三维公度锁定超胞（commensurate lock-in）的谐波子集**范围内，尚未实现 $(3+d)$D 非公度超空间群 `SSG` 枚举与 `msCIF` 导出；本边界在报告中明确标注，不伪造非公度结果。

---

## 8. 单斜与三斜子群晶胞的官网规范同余子群约化（ITA Vol. A §2.1.3 & §9.3）

- **对应模块**：`ISODISTORT/backend/utils/lattice.py` (`_lagrange_gauss_2d`, `_shortest_in_2d_parity_coset`, `reduce_monoclinic_triclinic_basis`)、`ISODISTORT/application/session/core_api.py` (`_canonicalize_subgroup_cells`)
- **理论依据**：
  - *International Tables for Crystallography*, Vol. A (ITA), §2.1.3（单斜 unique-axis-$b$ Cell Choice 1 规范）与 §9.3（Niggli 约化晶胞）[ITA]；
  - I. Křivý & B. Gruber (1976), *Acta Cryst.* A32, 297–298（统一 Niggli 约化算法与终止性证明）；
  - H. T. Stokes & D. M. Hatch (2005), *J. Appl. Cryst.* 38, 237–238（`FINDSYM` 晶胞规范化范式，ISODISTORT 官网同源）[Findsym2005]；
  - 2 维格约化的 Lagrange–Gauss Voronoi 定理（对钝角约化基 $(\mathbf{u}_1, \mathbf{u}_2)$ 满足 $\|\mathbf{u}_1\| \le \|\mathbf{u}_2\|$ 且 $-\frac{1}{2}\|\mathbf{u}_1\|^2 \le \mathbf{u}_1\cdot\mathbf{u}_2 \le 0$，商群 $\Lambda / 2\Lambda$ 的三个非平凡陪集 $(1,0), (0,1), (1,1) \pmod 2$ 的最短非零向量恰为 $\mathbf{u}_1, \mathbf{u}_2, \mathbf{u}_1+\mathbf{u}_2$）。
- **问题根源（最小反例）**：单机版 `iso 9.6.1` 对单斜/三斜子群（SG 1–15）仅按纯代数格点关系输出基矢，未结合母相实空间度规 $L_P$ 做晶胞约化。例如 `EuAl4`（$I4/mmm$，$a=4.398\,\text{Å}, c=11.174\,\text{Å}$）的 `N1+_P1`（SG 12，$C2/m$）由 `iso` 输出基矢 `(0,0,-1),(1,0,0),(1/2,-1/2,1/2)`，对应 $a=11.174\,\text{Å}, c=6.395\,\text{Å}, \beta=150.77^\circ$；而 ISODISTORT 官网输出同格点的约化基矢 `(0,0,-1),(1,0,0),(1/2,-1/2,-1/2)`，对应 $a=11.174\,\text{Å}, c=6.395\,\text{Å}, \beta=150.77^\circ$ 或更短的钝角胞（如 `X1+_P2` SG 15 $C2/c$：未约化 $\beta=145.69^\circ$ vs 官网约化 $\beta=103.52^\circ$，`N1+_C1` SG 2 $P\bar{1}$：未约化 $b=11.592\,\text{Å}, \alpha=112.57^\circ$ vs 官网 Niggli 约化 $b=6.395\,\text{Å}, \alpha=70.11^\circ$）。
- **定理（保持 ITA unique-axis-$b$ Cell Choice 1 Hall 对称操作模 1 不变的精确同余子群）**：
  设子群在当前基下的晶格行矩阵为 $L = B L_P$，且单斜群（SG 3–15）满足唯一轴 $\mathbf{b} \perp \text{span}(\mathbf{a}, \mathbf{c})$。考虑只作用在 $(\mathbf{a}, \mathbf{c})$ 平面并保定向的幺模变换
  $$U = \begin{pmatrix} p & 0 & q \\ 0 & \det U_2 & 0 \\ r & 0 & s \end{pmatrix} \in \text{SL}(3, \mathbb{Z}), \qquad U_2 = \begin{pmatrix} p & q \\ r & s \end{pmatrix} \in \text{GL}(2, \mathbb{Z}),\quad \det U_2 = \pm 1.$$
  设子群的 Seitz 操作在原基下为 $(R, \mathbf{t})$，则新基 $B' = U B$ 下的共轭操作为 $(U^{-\top} R U^\top, U^{-\top} \mathbf{t} \pmod 1)$。因单斜点群矩阵在 $(a,b,c)$ 下均为对角阵（$\pm I, \text{diag}(-1,1,-1), \text{diag}(1,-1,1)$），线性部分 $U^{-\top} R U^\top = R$ 对任意 $U_2 \in \text{GL}(2, \mathbb{Z})$ 恒不变；而平移部分模 1 不变当且仅当：
  1. **SG 3, 4, 6, 10, 11**（$P$ 心且无 $c$ 滑移，平移分量仅在 $b$ 方向）：无 $a,c$ 模 2 约束，$U_2 \in \text{GL}(2, \mathbb{Z})$。取 Lagrange–Gauss 钝角约化基，得 $\|\mathbf{a}'\| \le \|\mathbf{c}'\|$ 且 $\beta' \ge 90^\circ$。
  2. **SG 5, 8, 12**（$C$ 心平移 $(\frac{1}{2},\frac{1}{2},0)$，无 $c$ 滑移）：要求 $U^{-\top}(\frac{1}{2},\frac{1}{2},0)^\top \equiv (\frac{1}{2},\frac{1}{2},0)^\top \pmod 1$，即 $q \equiv 0 \pmod 2$（等价于 $\mathbf{a}' \equiv \mathbf{a} \pmod{2\Lambda}$），对应同余子群 $U_2 \in \Gamma^0(2)$。由 Voronoi 定理，在 $\mathbf{a} + 2\Lambda$ 陪集内取唯一最短向量 $\mathbf{a}'$，再在互补非平凡陪集内取最短向量并沿 $\mathbf{a}'$ 整数约化且令 $\mathbf{a}'\cdot\mathbf{c}' \le 0$。
  3. **SG 7, 13, 14**（$P$ 心，$c$ 滑移平移 $(0, 0, \frac{1}{2})$ 或 $(0, \frac{1}{2}, \frac{1}{2})$）：要求 $U^{-\top}(0,0,\frac{1}{2})^\top \equiv (0,0,\frac{1}{2})^\top \pmod 1$，即 $r \equiv 0 \pmod 2$（等价于 $\mathbf{c}' \equiv \mathbf{c} \pmod{2\Lambda}$），对应同余子群 $U_2 \in \Gamma_0(2)$。同理先取 $\mathbf{c} + 2\Lambda$ 中最短向量 $\mathbf{c}'$，再补全并沿 $\mathbf{c}'$ 钝角约化 $\mathbf{a}'$。
  4. **SG 9, 15**（$C$ 心且含 $c$ 滑移）：同时要求 $q \equiv 0$ 且 $r \equiv 0 \pmod 2$（即 $\mathbf{a}' \equiv \mathbf{a}$ 且 $\mathbf{c}' \equiv \mathbf{c} \pmod{2\Lambda}$），对应主同余子群 $U_2 \in \Gamma(2)$。直接由 Voronoi 定理分别取 $\mathbf{a} + 2\Lambda$ 与 $\mathbf{c} + 2\Lambda$ 的唯一最短向量，并调整 $\mathbf{c}'$ 符号使 $\beta' \ge 90^\circ$（$\det U_2 = \pm 1$ 自动保证）。
  5. **SG 1, 2**（三斜 $P1, P\bar{1}$）：全部 Seitz 操作仅含 $\pm I$，平移为 0，故在完整 $\text{SL}(3,\mathbb{Z})$ 下由 `spglib.niggli_reduce`（Křivý–Gruber 1976）得到唯一右手 Niggli 约化胞（若 $\det U = -1$ 则取 $-U$ 保持右手定向且晶格参数不变）。
- **容差与不变量检验**：
  - 唯一轴正交检查容差：`1e-4`（无量纲余弦）；
  - 精确有理基更新：$B' = U B$ 严格在 `Fraction` 上执行，保证 $\det U = +1$、体积与超胞指数 `size` 精确守恒、且约化前后 Hall 空间群 Seitz 集合在模 1 下完全一致；
  - 独立对照验证：在 `4310_tetra.cif`、`EuAl4 Parent.cif`、`NdNiO2 own.cif` 的全部 10/10 个单斜/三斜官网基准算例（涵盖 SG 2、SG 8、SG 10、SG 12、SG 14、SG 15）上，晶胞 6 参数 $(a, b, c, \alpha, \beta, \gamma)$ 与官网 5 位小数精确一致（`cell_max_diff = 0.00000`），且所有位移/应变模式 `max_sn = 0.00000`, `max_dn <= 0.00003`。
