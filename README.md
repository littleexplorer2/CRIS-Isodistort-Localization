# CRIS

CRIS 提供 [ISODISTORT](ISODISTORT/README.md) 的本地晶体畸变分析。可加载母相 CIF、搜索子群和计算模式，再导出 CIF、IsoVIZ、模式详情或 TOPAS 文件。Method 4 可用母相与女儿相结构分解畸变模式。

ISODISTORT 的独立比较工具位于 `ISODISTORT/tests/validation/`，用于比较已经冻结的本地结果与官网参考。它属于独立的验证链。仓库版本以 [`VERSION`](VERSION) 为准。

本地 ISODISTORT 的功能范围以现有网页为准。官网内置在线结构查看、Distortion Generate 和 Domains 不在当前网页范围内。有限测试通过只证明已覆盖的输入域；当前能力、限制及验证证据分别见子项目 README 和[验证报告](ISODISTORT/docs/BUGFIX_VALIDATION_REPORT.md)。

## 已有环境：直接开始

本机将三个项目平行放在 `E:\CRIS`、`E:\CRIS_REA` 和 `E:\CRIS_download`。其他机器可整体改用另一父目录。已安装依赖时，在 PowerShell 进入实际的 CRIS 目录。

```powershell
Set-Location -LiteralPath 'E:\CRIS'
.\run_cris.ps1 setup_cris.py doctor --project isodistort
.\run_cris.ps1
```

最后一条命令默认运行 `ISODISTORT\main_web.py`。终端显示实际访问地址并尝试打开浏览器；在网页中按 **Parent CIF → Load → Types → Change → Method → OK → Distortion** 操作。详细字段及下载位置见 [ISODISTORT 使用说明](ISODISTORT/README.md)。

## 第一次部署（Windows）

### 1. 准备源码和系统环境

新机器可克隆仓库，也可解压源码 ZIP：

```powershell
git clone https://github.com/littleexplorer2/CRIS-Isodistort-Localization.git CRIS
cd CRIS
```

后文命令均在包含 `setup_cris.py`、`run_cris.ps1` 和 `ISODISTORT/` 的 **CRIS 根目录**运行。

需要的组件：

- Python **3.10 或更高**。命令示例使用 `py -3.10`；如果已安装的是 3.12，请统一替换为 `py -3.12`，或确认版本后使用 `python`。
- Windows 上的 ISODISTORT 需要 **WSL 和已完成首次初始化的默认 Linux 发行版**，用于运行 Linux 版 ISOTROPY。
- VESTA 是查看导出 CIF 的可选外部程序。

先检查：

```powershell
py -3.10 --version
wsl --status
wsl --list --verbose
wsl -e sh -c "echo CRIS_WSL_OK"
```

WSL 未安装或没有默认发行版时，先完成 Windows 的 WSL 安装与发行版初始化。Python 包安装不能代替这一步。

### 2. 核对外部程序

ISODISTORT 使用随项目冻结的 Linux ISOTROPY 文件：

```text
ISODISTORT/resources/isobyu/
  iso
  findsym
  smodes
  data_*.txt
  comsubs           可选
```

该目录是只读计算资源，不存放具体晶体的官网答案。安装器不会下载、更新或改写其中的文件；如果分发副本缺失，先核对分发内容和 [ISOTROPY Suite 官网](https://iso.byu.edu/isotropy.php)。Windows 下也需要 Linux 版程序，不能用 `iso.exe` 替换。

导出的 CIF 可在 VESTA 中打开。本机的 `launchers/VESTA.lnk` 指向 VESTA 安装位置，由 Git 忽略。

### 3. 安装 Python 依赖

从 CRIS 根目录安装 ISODISTORT 的依赖。

```powershell
py -3.10 setup_cris.py install
```

安装器在 `CRIS/.venv` 创建或复用**同一个实体环境**，安装 ISODISTORT 声明的依赖，创建必要运行目录，然后执行部署诊断。`--dev` 额外安装测试和检查依赖。已有环境通常直接复用；`--recreate` 会删除并重建 `.venv`，不是常规安装或更新步骤。

**安装入口以根目录 `setup_cris.py` 为准。** `ISODISTORT/main_requirement.py` 与 `main_web.py` 同在子项目根，作为兼容入口转发到同一个部署器，自动选择 `install --project isodistort`；通过绝对路径也可从其他工作目录调用。

### 4. 检查部署结果

```powershell
.\run_cris.ps1 setup_cris.py doctor
```

诊断的 `PASS` 表示该项部署检查通过，`WARN` 需按提示判断，`FAIL` 表示运行条件未满足。有 `FAIL` 时退出码为 1；仅 `PASS/WARN` 时为 0。可加 `--json` 输出机器报告。部署检查通过不等于科学结果已通过验证。

`run_cris.ps1` 从 `.venv/pyvenv.cfg` 找到基础 Python，再加载实体 `.venv` 内的依赖，以隔离 WSL 启动进程与项目依赖。它不创建另一套环境，也不要求先激活 `.venv`。需要 WSL 的网页、脚本和测试统一使用这个入口。

若 PowerShell 的执行策略阻止启动本地脚本，可运行：

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\run_cris.ps1
```

### 离线安装

在与目标机器相同的操作系统、CPU 架构和 Python 版本上先下载依赖：

```powershell
py -3.10 setup_cris.py download --wheelhouse E:\cris-wheels
```

把完整目录复制到离线机器，再在 CRIS 根目录执行：

```powershell
py -3.10 setup_cris.py install --wheelhouse E:\cris-wheels
```

开发环境在两条命令中都加 `--dev`。默认下载兼容 wheel，支持源码构建的部署可使用 `--allow-source`。在 Windows 上还需单独准备 WSL。

## 输入、结果和目录放在哪里

```text
CRIS/
  setup_cris.py / run_cris.ps1 / VERSION   仓库部署、启动和版本入口
  .venv/                                ISODISTORT 的 Python 环境
  .gitkeep                              根目录中的占位文件，不是运行入口
  launchers/                            本机 VESTA 快捷方式
  ISODISTORT/                           科学计算与本地网页
    main_web.py                         网页入口
    main_requirement.py                 转发到统一安装器
    backend/ application/ frontend/     三层产品代码
    resources/                          配置、只读通用程序与数据库
    tests/                              自动测试、手工审计与 validation 支持包
    docs/                               使用之外的计划、证据、理论与清单
    output/                             本地运行和验证产物
  tests_repo/                           仓库部署、架构与打包检查
CRIS_REA/                               同级研究工作区，分支 codex/cris-rea
CRIS_download/                          同级官网采集工具，分支 codex/cris-download，数据仅在本机
  experiment_data/                      只读实验输入
  webpage_info/                         官网页面存档
  output_compare/                       官网历史输出（只读）
  official_output/                      新正式官网输出
```

源码 ZIP/Git 不保证包含本机只读数据、实验文件、或快捷方式；这些材料需保留或按其来源取得，安装器不会生成它们。

- **网页下载**：保存到浏览器的下载位置或你在“另存为”中选择的位置。网页 ZIP 当次计算生成，不会自动落到 `ISODISTORT/output/`，也不会扫描旧输出目录。
- **Python API 输出**：按调用中指定的目录保存；配置中的运行输出默认位于 `ISODISTORT/output/`。
- **机器验证报告**：放在 `ISODISTORT/output/validation/`；正式操作见[手工验证说明](ISODISTORT/docs/MANUAL_VALIDATION.md)。
- **官网采集与实验**由同级工作区负责。采集技能与命令见 [CRIS_download](../CRIS_download/README.md)。

GD 可放在其他目录。用本项目的 run_cris.ps1 启动 isodistort_to_gd.py 时，启动器将 CRIS_ROOT 传给子进程，退出即恢复。GD 拟合仍使用自身 Python 环境。项目根目录由入口文件位置推导。移动后请核对快捷方式目标和 `.venv/pyvenv.cfg` 中的基础解释器。

仓库命令统一使用 `run_cris.ps1` 或 `.\.venv\Scripts\python.exe -m <模块>`。如果迁移后 `pip.exe` 或 `pytest.exe` 仍指向旧解释器，可用 `.\.venv\Scripts\python.exe -m pip` 或 `.\.venv\Scripts\python.exe -m pytest`。需要重建环境时，可使用根安装器的 `--recreate`。

## 配置与科学数据边界

配置各有唯一入口：

- [ISODISTORT 配置](ISODISTORT/resources/config/settings.yaml)：ISOTROPY 路径、科学容差、端口、超时与本地输出目录。
- [比较器配置](ISODISTORT/tests/validation/config/settings.yaml)：已有比较文件目录、容差和严格模式。

配置内的相对路径按相应配置目录解析，具体覆盖方式见子项目 README。`resources/isobyu/`、实验原始输入、既有官网页面与输出保持只读。官网下载与归档按[下载清单](ISODISTORT/docs/DOWNLOAD_CHECKLIST.md)及其登记规则执行，不在本 README 重复维护下载状态。

**官网结果只用于独立审计，不能进入本地计算。** 搜索、模式构造、归一化、拟合、缓存和导出都不得读取或回填官网答案。科学比较先固定独立输入，再运行并冻结本地结果，最后才读取官网参考；比较器不会生成或修补结构。

## 维护与故障排查

更新代码前先检查并保留本地修改。依赖变化后重新执行 `setup_cris.py install`，通常无需重建环境，再运行对应 `doctor`。

- **终端打印地址但没有浏览器**：手动打开终端显示的最终 URL。打印启动请求只证明已分发，不证明浏览器页面已正确显示。
- **`Wsl/E_ACCESSDENIED`**：从 CRIS 根目录使用 `.\run_cris.ps1 <Python 参数>`；核对基础 Python 仍存在。不要另建一套项目环境绕过。
- **缺少二进制、数据库或 Python 包**：按 `doctor` 的具体失败项核对分发资源、配置和依赖。
- **计算超时后不能继续**：网页重新上传母相，Python 重新创建会话；不要继续复用已经失效的运行实例。
- **没有参考材料或比较项**：缺失不算通过，也不能用本地产物填官网目录。按下载清单处理。

开发检查从 CRIS 根目录运行：

```powershell
.\run_cris.ps1 -m pytest tests_repo -q --tb=line
.\run_cris.ps1 -m pytest ISODISTORT\tests -q --tb=line
```

这两条分别检查仓库集成与 ISODISTORT；需要先安装 `--dev` 依赖。按模块单独检查的路径和命令见 [ISODISTORT 功能检查](ISODISTORT/tests/README.md)。真实 WSL 计算、官网差分及 GUI 验收有各自条件，不能用静态检查或进程启动代替。

## 继续阅读

- [ISODISTORT README](ISODISTORT/README.md)：网页字段、四种 Method、导出、Python API 和能力限制。
- [DOWNLOAD_CHECKLIST](ISODISTORT/docs/DOWNLOAD_CHECKLIST.md)：唯一人工下载操作清单。
- [MANUAL_VALIDATION](ISODISTORT/docs/MANUAL_VALIDATION.md)：长时及手工验证命令。
- [BUGFIX_VALIDATION_REPORT](ISODISTORT/docs/BUGFIX_VALIDATION_REPORT.md)：当前验证证据和缺口。
- [DEVELOPMENT_PLAN](ISODISTORT/docs/DEVELOPMENT_PLAN.md)：待修问题及后续计划。
- [理论参考资料库](ISODISTORT/docs/reference_library/README.md)：科学来源、完整推导、适用域和能力映射。
- [AGENTS.md](AGENTS.md) 与 `ISODISTORT/agent.md`：开发边界和模块职责。
