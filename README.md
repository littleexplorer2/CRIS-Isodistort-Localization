# CRIS_REA

本分支维护用于核对空间群、晶格交集、来源指纹和记录覆盖范围的离线审核工具。早期重建应用可以从 Git 历史查阅。

使用 Python 标准库运行回归。

    python -B -m unittest discover -s tests -p "test_*.py"

这些测试覆盖审核工具的合成输入、证书和异常情况。完整研究证据和原生程序工作目录保存在本机档案中。

## 本机目录与隔离副本

本机的 CRIS、CRIS_REA 可放在同一个父目录中。导入已核对身份的本地分发文件时，可从 CRIS_REA 根目录执行以下命令。

```powershell
python tools/import_vendor.py '..\CRIS\ISODISTORT\resources\isobyu'
```

运行目录内的 `isodata/` 是原始分发文件的隔离副本。需要重新执行依赖这些副本的历史复核时，按保存的成员清单与 SHA-256 从 `vendor/isobyu/` 还原到该批次记录的路径。原始发行包与实验记录均为只读。
冻结清单列出的文件按证据原件管理，包括已登记的观察器字节码。
