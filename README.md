# ISOTROPY Linux ELF 逆向研究

本机目录为 E:\CRIS_REA，与 E:\CRIS 和 E:\CRIS_download 平行。重建源码和验证器按脚本位置定位，标准群核查使用环境变量 FC 或 PATH 中的 gfortran。从任意目录可运行以下命令。

~~~powershell
& E:\CRIS\.venv\Scripts\python.exe -B -X utf8 -m unittest discover -s E:\CRIS_REA\results\prior\tests
wsl.exe -- python3 -B /mnt/e/CRIS_REA/重建/验证/标准群型/audit/review_standard.py
~~~

[Fortran 重建](重建/源码/README.md)和[核验范围](重建/验证/REPORT.md)以当前目录为准。旧 WSL 日志内的工作目录保留观测原文。重建清单随活动脚本更新，原清单留在本机迁移报告的备份内。旧版工具的完整证据树需要在对应历史检出中单独提供。


## 公开检出与本地存档

本分支发布研究报告、脚本、索引、独立编写的 Fortran 源码、合成测试和核验清单。下文及研究报告中的原生工作区、反编译归档、数据库、发行包和逐次运行记录仅在本地可用。完整清单也覆盖这些未发布的文件，在本机完整目录检查。旧研究版本可从 Git 父提交恢复。

标准群审查需要 GNU Fortran。编译器不在 PATH 时，使用 wsl.exe -- env FC=<WSL编译器绝对路径> python3 -B /mnt/e/CRIS_REA/重建/验证/标准群型/audit/review_standard.py。只需在进程环境中配置路径。

## 本地研究目录

2026-12-08 在 Ubuntu WSL2 用 REA 7.0.0、Ghidra 12.2、GDB 17.1 和 Rizin 0.9.1 对 BYU 的五个 ELF 完成独立静态处理和定向原生观测。重点是 iso 的子群与缓存路径，同时覆盖 FINDSYM、CIF 转换、SMODES 和 COMSUBS 的正常入口。

- [results](results/README.md) 保存本轮结论、可检索代码归档、覆盖和可运行核验器。[上一轮核心成果](results/prior/README.md)
- [process](process/README.md) 保存本轮来源、REA 输出、重放脚本、关键 Ghidra checkpoint 和运行证据。[WSL 字节校验清单](process/SHA256SUMS)
- [vendor/isobyu](vendor/isobyu) 存放 Windows 原地保留的只读发行包。五个 ELF 与本轮独立下载的版本逐字节一致。[原始包指纹](results/prior/source-manifest.json)

旧版批次、重复输出及旧工具环境已从本机恢复目录直接删除。此工作树用于逆向研究，科学核验范围见结果说明。
