# WSL 逆向过程

这里保存 2026-12-08 这一轮及 286 个剩余地址续查的研究过程。Linux 工作目录、下载、反编译和运行都位于 WSL 原生文件系统，Windows 旧仓库文件没有参与本轮运行。静态模型、原生观测和精确数学检查分别来自反编译、真实进程与独立公式。已核对原始发行文件的前后 SHA-256。[工具指纹](toolchain.txt) · [官方下载记录](acquisition.txt) · [输入指纹](source.sha256)

- [static](static) 包含五个 ELF 的标头、压缩符号表、REA 结果和逐地址原始日志。定向补跑、Rizin 观测和可恢复的 ISO Ghidra 数据库也保存在这里。
- [iso](iso) 保存九次命令观测、三次 GDB 见证、缓存内容与实际调用点核验。探针的数据库访问是只读，程序写入自己的运行目录。
- [auxiliary](auxiliary) 保存四个配套程序的合成输入、对照、输出以及 GDB 与机器码核验。
- [followup](followup/README.md) 保存 286 项按地址补做的过程及源码溯源检查。
- [SHA256SUMS](SHA256SUMS) 固定交付时的 WSL 结果和证据字节。核查范围截至 WSL 冻结点。

克隆或重放时，用本地独立取得的同版 Linux 发行包和新建的 Linux 工作路径。下面的命令在 WSL 的交付树中执行，iso 的探针对所记录 SHA-256 限定其断点地址。静态全量导出耗时数分钟，reproduce-large-functions.sh 另处理大函数。

~~~sh
bash process/reproduce-static.sh /path/to/isobyu /path/to/new-static-work
bash process/reproduce-large-functions.sh /path/to/isobyu /path/to/new-static-work
python3 -B process/assemble_static.py /path/to/isobyu /path/to/new-static-work /path/to/new-assembled
python3 -B process/iso/probe_iso.py /path/to/isobyu /path/to/new-iso-work /path/to/new-iso-evidence
python3 -B process/iso/match_calls.py /path/to/isobyu/iso /path/to/new-iso-evidence/findings.json /path/to/new-iso-evidence/call-sites.json
~~~

ISO checkpoint 含 Ghidra 12.2 的初始 Program 和元数据，供继续分析时从副本启动。文件名和校验见 [checkpoint](static/iso/checkpoint)。

配套程序重放选项见 [reproduce.py](auxiliary/reproduce.py)。本次变更限于研究目录和研究工具，晶体学结论及其适用条件见 [结果说明](../results/README.md)。
