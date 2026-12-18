# GD — EuAl4 畸变模式振幅梯度下降拟合

本目录使用 TensorFlow / Keras 将实验衍射强度（HKL + `intensity_exp`）拟合到母相 EuAl4（四方 `I4/mmm`，$a\approx 4.402\,\text{\AA}$，$c\approx 11.163\,\text{\AA}$）沿 **LD1 / C1** 子群的位移模式振幅上。

- `LD1_C1_gradient_descent_tianren.ipynb`：只读原始参考笔记本（不写出共享 CSV）。
- `GD_modified.ipynb`：可修改的工作副本，在分析振幅后调用 `save_best_model_parameters(...)` 自动导出 CSV 至 `<工作盘>/Best_Model_Parameters/LD1_C1/LD1_C1_best_model_parameters.csv`。
- 权限边界、测试科目与 Agent 规则见同目录 [`agent.md`](agent.md)。

## 1. 环境与输入准备

### 1.1 Python 环境（不与 CRIS `.venv` 共用）

需要 Python 3.12.x 与 TensorFlow；`main_requirement.py` 会清除父进程 `PYTHONHOME`、`PYTHONPATH`、`VIRTUAL_ENV`、`__PYVENV_LAUNCHER__` 以避免误检外部环境：

```powershell
cd <工作盘>\GD
python main_requirement.py
# Jupyter 内核选择 .\.venv\Scripts\python.exe
```

### 1.2 模式输入文件与本地生成

参考笔记本默认路径指向 `D:\OneDrive\PhD\Projects\2511HXRD\Refinement\LD1\C1`（`sub_name = path\LD1_C1`）及 `...\Data Process\table\All Combined.csv`。若本机无该目录，可用 CRIS 启动器从本地 ISODISTORT 生成模式输入（默认母相 `../CRIS_download/experiment_data/EuAl4 Parent.cif`，可用 `--cif` 指定）：

```powershell
cd <工作盘>\GD
..\CRIS\run_cris.ps1 .\isodistort_to_gd.py --irrep LD1 --opd C1 --k LD --k-params 1/6 --nmod 0
```

生成文件位于 `generated\LD1_C1\`（并在当前目录放置 `LD1_C1_alris_functions.py` 供导入）。在 `GD_modified.ipynb` 中将 `path` 指向 `generated\LD1_C1`（实验 `All Combined.csv` 仍须自备）：

| 文件 / 模块 | 用途 |
| --- | --- |
| `LD1_C1_mario_mode_names.txt` | 统计 `mode_num`（非空行数，LD1/C1 为 48） |
| `LD1_C1_norm_factors.txt` | 振幅进入结构因子前的缩放 `norm_factors` |
| `LD1_C1_max_bound_vectors.txt` | 各振幅绝对上界（乘单位振幅最大笛卡尔位移 $=1\,\text{\AA}$，供 Keras 裁剪） |
| `LD1_C1_displacive_modes.txt` | 空白分隔、无表头；第 2 列为模式全名 |
| `All Combined.csv` | 实验点，至少含 `h, k, l, intensity_exp` |
| `LD1_C1_alris_functions.py` | 提供 `transform_list_hkl_p63_p65`、`atom_position_list`、`get_structure_factors`（及注释掉的 `_CO` 版本） |

## 2. 拟合模型与执行流程

在 Jupyter 中按顺序执行（建议 Restart Kernel → Run All）：

| 环节 | 核心内容 |
| --- | --- |
| 配置与初始化 | `KMP_DUPLICATE_LIB_OK`、随机种子 1、`reload(LD1_C1_alris_functions)`、固定 Debye–Waller `w = 0.001`、强度归一化常量 `intensity_normalization ≈ 26915.86`。 |
| HKL 网格对齐 | `fn_all_hkl_list()` 生成 $h\in[-10,10]$（21 点）、$k\in[-4,4]$（9 点）、$l\in[-10-1/6, 10+1/6]$（步长 $1/6$，123 点）网格；`make_hkl_indices` 将 HKL 乘 6 取整匹配约 4818 个实验点并生成 `hkl_indices`。 |
| 特征与标签 | `features` 形状 `(n_features, 3)`；`labels = intensity_exp / intensity_normalization`；`labels_err` 当前未传入 `sample_weight`（损失不加权）。 |
| 前向 `fun_tf` | 缓存变换后的全网格 HKL、$|Q|$ 与 $e^{-w|Q|^2}$；对输入振幅乘 `norm_factors` → `atom_position_list` → `get_structure_factors` → $I=|F|^2\cdot\mathrm{DW}$ 归一化到 $[0,1]$ → `tf.gather(..., hkl_indices)`。 |
| Keras 层 `FunAsLayer` | 可学习权重 `param`（形状 `(mode_num,)`，标准差 `0.05` 正态初始化），约束裁剪至 `[-max_mode_amps, +max_mode_amps]`。 |
| 损失与训练 | 晶体学 R 因子 $R = \sum|\sqrt{I_{\mathrm{obs}}}-\sqrt{I_{\mathrm{calc}}}| / \sum\sqrt{I_{\mathrm{obs}}}$（开根前截断下界 `1e-8`，非 MSE）。默认 Adam `lr=[2e-3]`、`n_epochs=1000`、`n_iter=1`、全批量 `shuffle=False`；完整训练 R 因子约 `0.442`。 |
| 分析与绘图 | 打印 `best_pars[i] / max_mode_amps[i]` 并绘制初始/最终权重直方图、卫星点平面图（`plot_plane_sim_vs_exp_DIM3_CO`）、Bragg 平面图（`..._bragg`）、parity 图及相对误差直方图（$h=0\dots 8$）。`GD_modified.ipynb` 随后自动导出 CSV。 |

## 3. ISODISTORT 接口与数值合同

- 转换器经 CRIS 三层接口 `application.session.IsoDistort.displacement_snapshot()`（v1 不可变快照，读取后关闭会话）与 `backend.export.distortion_formats.cart_normalized_mode_matrix` 取数，不读取会话私有缓存；同 IR/OPD 多候选时明确拒绝。快照坐标为**应用子原点之前的基超胞**。
- **倒易与归一化约定**：行基 `A_child = B A_parent` 对应 `h_child = h_parent B.T`（已修正旧版直接用 `B` 的非对称基错误）。`parent_cells_in_supercell` 按精确有理 `|det B|` 计算，仅支持正整数指数。无量纲 GD 系数按每个“所表示母胞”的均方位移为 $1\,\text{\AA}^2$ 归一化（若母胞为中心化惯用胞，不可直接等同于 ISO 原胞 $A_s/A_p$），且 `a_max * d_max = 1 Å`。
- **float32 边界校验**：转换后复检有限性、非零模式列、正参数、形状及矩阵/倒易晶格非奇异性，双精度有限但单精度超域即拒绝；写入前完成全部校验与文本生成。

## 4. 常见失败排查

1. **找不到 `LD1_C1_alris_functions`**：用 CRIS `.venv` 运行 `isodistort_to_gd.py` 生成。
2. **`FileNotFoundError` (`D:\OneDrive\...`)**：在 `GD_modified.ipynb` 更改 `path` / `data_path`，勿改只读参考本。
3. **无 TensorFlow**：先运行 `python main_requirement.py`，再选 `GD/.venv` 内核。
4. **HKL 匹配数为 0**：检查实验表 $l$ 能否落到 `1/6` 步长网格（`SCALE_FACTOR = 6`）。
5. **振幅全 0 或顶界**：检查 `max_mode_amps` / `norm_factors` 长度是否等于 `mode_num`，并调整学习率。
