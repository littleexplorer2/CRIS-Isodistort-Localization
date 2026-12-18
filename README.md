# ISOTROPY Linux ELF 逆向研究

本机目录为 `E:\CRIS_REA`（与 `E:\CRIS`、`E:\CRIS_download` 平行）。重建源码与验证器按脚本位置定位，标准群核查通过 `FC` 或 `PATH` 调用 GNU Fortran。

## 快捷复核命令

```powershell
& E:\CRIS\.venv\Scripts\python.exe -B -X utf8 -m unittest discover -s E:\CRIS_REA\results\prior\tests
wsl.exe -- python3 -B /mnt/e/CRIS_REA/重建/验证/标准群型/audit/review_standard.py
# gfortran 不在 PATH 时：wsl.exe -- env FC=<WSL编译器绝对路径> python3 -B /mnt/e/CRIS_REA/重建/验证/标准群型/audit/review_standard.py
```

## 核心专题与研究目录

2026-12-08 在 Ubuntu WSL2 使用 REA 7.0.0、Ghidra 12.2、GDB 17.1 与 Rizin 0.9.1 完成 BYU 五个 ELF（`iso`、`findsym`、`findsym_cifinput`、`smodes`、`comsubs`）的静态分析与定向原生观测：

- **最新专题复核**：[非 Γ 表示与仿射乘法](results/AFFINE_REVIEW_20261218.md) · [等价畴核查](results/DOMAIN_REVIEW_20261218.md) · [均匀场与反例](results/FIELD_REVIEW_20261218.md)
- **Fortran 重建与验证**：[重建源码说明](重建/源码/README.md) · [通用核验报告](重建/验证/REPORT.md) · [2026-12-18 晶体组合独立验证](重建/验证/晶体组合/REPORT.md)
- **[results/](results/README.md)**：本轮结论、9,515 函数静态代码索引与核验器（[上一轮核心成果](results/prior/README.md)）
- **[process/](process/README.md)**：来源记录、REA 输出、重放脚本、Ghidra checkpoint 与 [WSL 字节校验清单](process/SHA256SUMS)
- **[vendor/isobyu/](vendor/isobyu)**：只读原始发行包，与本轮独立下载版本逐字节一致（[原始包指纹](results/prior/source-manifest.json)）

## 公开检出与本地存档边界

本分支公开发布研究报告、脚本、索引、独立编写的 Fortran 源码、合成测试与核验清单；原生工作区、反编译归档、数据库、发行包及逐次运行记录仅保存在本机完整目录（旧版研究记录可从 Git 父提交恢复，旧 WSL 日志保留观测原文）。本工作树用于逆向研究，科学核验适用范围以各结果说明为准。
