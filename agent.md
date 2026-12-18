# GD — Agent Guide

## 0. 项目提示词（原文）

> 本文件夹存放 EuAl4 畸变模式振幅的梯度下降拟合代码，通常与 `CRIS/` 和 `Best_Model_Parameters/` 保持同级。`GD_modified.ipynb` 是可修改的工作副本；`LD1_C1_gradient_descent_tianren.ipynb` 是原始参考笔记本，**不允许修改**。`.venv/` 是本目录专用虚拟环境（Python 3.12 + TensorFlow），不要手改其中第三方包文件。实验衍射表、模式名、归一化因子、振幅上界等数据在笔记本里以外部路径读入，那些原始数据文件不允许改。`save_best_model_parameters.py` 负责把最佳模式振幅写入同级或显式配置的 `Best_Model_Parameters/`，允许修改。`main_requirement.py` 负责创建/复用 `.venv` 并安装依赖，允许修改。说明文档 `README.md`、本文件 `agent.md` 允许修改。

冲突时以本提示词的只读/可改边界为准；使用细节见同目录 [`README.md`](README.md)。

## 1. 目录职责与修改边界

| 路径 | 职责 | 权限 |
| --- | --- | --- |
| `GD_modified.ipynb` | 可迭代拟合工作副本（含自动导出 CSV） | 允许 |
| `LD1_C1_gradient_descent_tianren.ipynb` | 原始参考笔记本 | **禁止修改** |
| `save_best_model_parameters.py` | 最佳振幅导出至共享 CSV 目录 | 允许 |
| `isodistort_to_gd.py` | 本地 ISODISTORT Method 2 → 笔记本输入（用 CRIS `.venv` 跑） | 允许 |
| `generated/` | 转换器输出（不覆盖 `D:\` 原始精修文件） | 允许重生 |
| `LD1_C1_alris_functions.py` | 由 `isodistort_to_gd.py` 生成的结构因子模块 | 允许重生，勿手改或写死振幅 |
| `tests_dev/` | 转换器格式短测 | 允许 |
| `main_requirement.py` / `requirements*.txt` | GD `.venv` 维护与依赖声明 | 允许 |
| `README.md` / `agent.md` | 使用说明与 Agent 指南 | 允许 |
| `.venv/` | GD 专用环境（Python 3.12 + TensorFlow，不与 CRIS 共用） | **禁止**手改 `site-packages` |
| 外部数据（`D:\OneDrive\...` 下的 CSV / txt） | 实验强度与模式定义 | **禁止修改** |

## 2. 环境与运行约定

- **专用环境**：在本目录执行 `python main_requirement.py`（需 Python 3.12.x），Jupyter 内核选 `.\.venv\Scripts\python.exe`。
- **解释器寻址**：`py` 启动器仅按 major.minor 登记（`py -3.12.5` 会报错）；指定版本写 `py -3.12`，精确执行写 `.\.venv\Scripts\python.exe`。
- **工作流**：可选用 CRIS `.venv` 运行 `isodistort_to_gd.py` 输出至 `generated/LD1_C1/`，在 `GD_modified.ipynb` 将 `path` 指向该目录（实验 `All Combined.csv` 仍须自备）。

## 3. 核心工程与物理准则（强制）

1. **只改通用物理与工程逻辑，禁止硬编码拟合数值**：严禁将某次 `best_pars_overall` 抄入笔记本、`alris` 模块或导出脚本，严禁按 `if irrep == "LD1"` 硬编码；修改应作用于通用的结构因子前向、振幅约束、R 因子损失、HKL 对齐、归一化及 CSV 导出逻辑。
2. **区分实现 Bug 与优化/数据限制**：索引、列对齐、归一化错误须修复；局部极小、实验噪声或模式数不足如实写入 README，禁止改动原始实验 CSV 凑结果。
3. **单一责任与显式传参**：拟合归 `GD_modified.ipynb`，导出归 `save_best_model_parameters.py`，环境归 `main_requirement.py`，结构因子归 `isodistort_to_gd.py` 生成的 `alris` 模块。`best_pars_overall`、`mode_names`、`max_mode_amps`、`irrep`、`structure_type` 须显式传参，不得在导出模块读 Jupyter `globals()`。
4. **CSV 导出合同**：
   - 根目录优先级：`BEST_MODEL_PARAMETERS_DIR` → 同级 `Best_Model_Parameters/` → Desktop 旧布局回退。
   - 路径：`{irrep}_{structure_type}/{irrep}_{structure_type}_best_model_parameters.csv`（非法字符压为 `_`，同名覆盖）。
   - 列：`Mode, Mode Name, Best Model Parameter, Maximum Mode Amplitude, Normalized Amplitude`；`Mode` 按整数序号 `a1, a2, ..., a10` 排序。
5. **文档、清理与 Git**：行为变化同步更新 `README.md`（导出变化同步 `save_best_model_parameters.py` docstring，边界变化同步本文件）。结束后清理临时日志、截图及测试写出的假 CSV，勿提交 `.venv/`、`__pycache__/`、`.pytest_cache/` 或大输出副本。仅在用户明确要求时 commit/push，不改 `git config`、不做破坏性 rebase。

## 4. 验证科目与完成标准

默认完成标准**不要求**重跑满 1000 epoch 训练（仅在用户要求复现拟合时执行）；缺 TensorFlow 或外部数据时注明跳过项：

```powershell
# GD .venv 基础导入与导出路径检查
.\.venv\Scripts\python.exe -c "import tensorflow as tf, numpy, pandas; print(tf.__version__)"
.\.venv\Scripts\python.exe -c "from save_best_model_parameters import save_best_model_parameters, default_output_path; print(default_output_path(irrep='LD1', structure_type='C1'))"
.\.venv\Scripts\python.exe -m pytest -q --tb=line                           # 需 --dev
.\.venv\Scripts\python.exe -m ruff check save_best_model_parameters.py main_requirement.py

# 转换器格式短测（CRIS .venv，无需 TF / WSL）
..\CRIS\.venv\Scripts\python.exe -m pytest tests_dev -q --tb=line
```

- 改动 `GD_modified.ipynb` 前向/训练时：确认使用 `GD/.venv` 内核且自上而下可执行至 `fun_tf`/`FunAsLayer`；若用户要求复现训练，另核对最佳参数条数等于 `mode_num`、CSV 落盘正确且 R 因子无异常劣化。
- 交付前核对：未改任何禁止文件；相关短测已跑；测试假 CSV 已清理；未引入硬编码振幅；文档与代码同步。

## 5. 常见坑速查

| 现象 | 处理 |
| --- | --- |
| 内核非 3.12 或缺 TensorFlow / 误用 CRIS `.venv` | 运行 `python main_requirement.py`，内核选 `GD/.venv` |
| `py -3.12.5` 报找不到运行时 | 改用 `py -3.12` 或 `.\.venv\Scripts\python.exe` |
| `import LD1_C1_alris_functions` 失败 | 用 CRIS `.venv` 运行 `isodistort_to_gd.py` 重生，勿删参考本导入 |
| 读不到 `D:\OneDrive\...` | 在 `GD_modified.ipynb` 首单元格修改 `path` / `data_path` |
| `best_pars_overall is not defined` | 先完整执行训练循环，勿编造振幅 |
| 训练极慢 / `tf.function` retracing 警告 | 固定并缓存 HKL 网格，勿在循环内反复新建 `tf.function` |
