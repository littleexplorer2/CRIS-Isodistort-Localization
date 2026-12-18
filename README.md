# CRIS

CRIS 提供 [ISODISTORT](ISODISTORT/README.md) 本地晶体畸变分析：加载母相 CIF、搜索子群、计算对称模式、执行 Method 4 结构分解，并导出 CIF、IsoVIZ、模式详情和 TOPAS 文件。独立只读比较工具位于 `ISODISTORT/tests/validation/`；仓库版本以 [`VERSION`](VERSION) 为准。

当前本地产品范围以现有英文网页为准（不含官网在线结构查看、Distortion Generate 与 Domains）；能力边界与验证证据见 [ISODISTORT README](ISODISTORT/README.md) 和 [验证报告](ISODISTORT/docs/BUGFIX_VALIDATION_REPORT.md)。

## 1. 快速开始（已有环境）

本机将 `E:\CRIS`、`E:\CRIS_REA`、`E:\CRIS_download` 平行放置（其他机器可整体更换父目录）。在 CRIS 根目录执行：

```powershell
Set-Location -LiteralPath 'E:\CRIS'
.\run_cris.ps1 setup_cris.py doctor --project isodistort
.\run_cris.ps1
```

默认启动 `ISODISTORT\main_web.py` 并打印访问地址；网页主流程为 **Parent CIF → Load → Types → Change → Method → OK → Distortion**。

## 2. 首次部署（Windows）

1. **源码与系统前置**：克隆仓库或解压源码 ZIP，确认 **Python 3.10+**（示例用 `py -3.10`，若为 3.12 请对应替换）与已完成初始化的 **WSL 默认 Linux 发行版**（可选安装 VESTA 查看 CIF，快捷方式放 `launchers/VESTA.lnk`，Git 忽略）：
   ```powershell
   git clone https://github.com/littleexplorer2/CRIS-Isodistort-Localization.git CRIS
   cd CRIS
   py -3.10 --version
   wsl --status
   wsl -e sh -c "echo CRIS_WSL_OK"
   ```
2. **核对冻结的 Linux ISOTROPY 资源**：确认 `ISODISTORT/resources/isobyu/` 内存在只读的 `iso`、`findsym`、`smodes`、`data_*.txt`（及可选 `comsubs`）。Windows 下同样须使用 Linux 版（不可换为 `iso.exe`），安装器不会自动下载或改写该目录。
3. **安装依赖与体检**：
   ```powershell
   py -3.10 setup_cris.py install          # 开发测试加 --dev；重建环境用 --recreate
   .\run_cris.ps1 setup_cris.py doctor     # 加 --json 输出机器报告；PASS/WARN=0，FAIL=1
   ```
   根 `setup_cris.py` 为唯一安装器（在 `CRIS/.venv` 创建/复用实体环境）；`ISODISTORT/main_requirement.py` 为转发入口。`run_cris.ps1` 自动加载 `.venv` 并隔离 WSL 启动环境；若遇 PowerShell 执行策略阻止，运行：
   ```powershell
   powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\run_cris.ps1
   ```
4. **离线部署**：在同平台联网机下载 wheel 后拷贝至离线机安装（开发依赖同样加 `--dev`，源码构建加 `--allow-source`，WSL 仍须单独准备）：
   ```powershell
   py -3.10 setup_cris.py download --wheelhouse E:\cris-wheels
   py -3.10 setup_cris.py install --wheelhouse E:\cris-wheels
   ```

## 3. 目录布局与数据边界

```text
CRIS/
  setup_cris.py / run_cris.ps1 / VERSION   部署、启动与版本入口
  .venv/                                   实体 Python 环境
  launchers/                               本机 VESTA 快捷方式（Git 忽略）
  ISODISTORT/
    main_web.py / main_requirement.py      网页与转发安装入口
    backend/ application/ frontend/        三层产品代码
    resources/                             配置与只读 isobyu 程序/数据库
    tests/                                 自动测试、手工审计与 validation 支持包
    docs/                                  计划、验证报告、理论资料库与清单
    output/                                本地运行与验证产物
  tests_repo/                              仓库部署、架构与打包测试
CRIS_REA/                                  同级逆向研究工作区（分支 codex/cris-rea）
CRIS_download/                             同级官网采集工作区（分支 codex/cris-download）
  experiment_data/                         只读实验输入
  webpage_info/                            官网页面存档
  output_compare/                          官网历史输出（只读）
  official_output/                         新正式官网输出
```

- **输出去向**：网页 ZIP 保存至浏览器下载/另存位置；Python API 默认输出至 `ISODISTORT/output/`；机器验证报告位于 `ISODISTORT/output/validation/`。
- **跨项目协作**：`GD` 可置于其他目录，经 `run_cris.ps1` 运行 `isodistort_to_gd.py` 时自动注入 `CRIS_ROOT`，GD 拟合仍用其自身 `.venv`。迁移目录后须核对快捷方式与 `.venv/pyvenv.cfg`；命令统一走 `run_cris.ps1` 或 `.\.venv\Scripts\python.exe -m <模块>`。
- **唯一配置入口**：[ISODISTORT 配置](ISODISTORT/resources/config/settings.yaml)、[比较器配置](ISODISTORT/tests/validation/config/settings.yaml)。
- **科学隔离**：`resources/isobyu/`、原始实验输入及官网归档只读；**官网结果仅用于独立审计，严禁进入本地计算链**。

## 4. 开发检查与故障排查

```powershell
.\run_cris.ps1 -m pytest tests_repo -q --tb=line
.\run_cris.ps1 -m pytest ISODISTORT\tests -q --tb=line
```

- **未自动打开浏览器**：手动访问终端输出的最终 URL。
- **`Wsl/E_ACCESSDENIED`**：从 CRIS 根使用 `.\run_cris.ps1` 并确认 `.venv` 基础 Python 有效，勿另建环境绕过。
- **缺二进制/包**：按 `doctor` 失败项补齐资源、配置或依赖。
- **计算超时**：该运行实例立即失效，网页须重新上传母相，Python 须新建会话。
- **缺参考材料**：缺失不计通过，按 [下载清单](ISODISTORT/docs/DOWNLOAD_CHECKLIST.md) 处理。

## 5. 文档导航

- [ISODISTORT README](ISODISTORT/README.md)：网页操作、Method 1–4、导出、Python API 与科学边界
- [ISODISTORT 测试说明](ISODISTORT/tests/README.md) · [手工验证](ISODISTORT/docs/MANUAL_VALIDATION.md) · [下载清单](ISODISTORT/docs/DOWNLOAD_CHECKLIST.md)
- [验证报告](ISODISTORT/docs/BUGFIX_VALIDATION_REPORT.md) · [开发计划](ISODISTORT/docs/DEVELOPMENT_PLAN.md)
- [理论参考资料库](ISODISTORT/docs/reference_library/README.md) · [CRIS_download](../CRIS_download/README.md)
- [AGENTS.md](AGENTS.md) · [ISODISTORT/agent.md](ISODISTORT/agent.md)
