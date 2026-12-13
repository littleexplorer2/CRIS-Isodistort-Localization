# 原始 Fortran 源码的可取得性

本次检查限于已冻结的 BYU Linux 发行包及其中五个 ELF。ZIP 的 25 个成员均通过 CRC 核对，五个解包目标分别匹配 ZIP 内成员的 SHA-256。没有 Fortran 源码文件或独立调试文件。BYU Linux 发行说明给出的下载内容包括程序、数据、帮助和示例。[BYU 的 Linux 发行说明](https://iso.byu.edu/isolinux.php)

GNU readelf 检查到五个 ELF 都有 .symtab 和 .rodata，均缺少 .debug_*、.zdebug_*、.gnu_debuglink、.gnu_debugaltlink、.gnu_debugdata 和 .debug_sup。原生 REA 7.0.0 也报告没有 DWARF 编译单元及上述 GNU 调试链接。五个目标均保留 GNU Build ID，WSL 上对应的 /usr/lib/debug/.build-id 路径没有匹配的本机文件。Build ID 可以用来查找另行发布的同一构建调试文件，发行包没有提供这样的伴随文件。[逐目标检查记录](findings.json) · [GDB 独立调试文件说明](https://sourceware.org/gdb/current/onlinedocs/gdb.html/Separate-Debug-Files.html)

ELF 中仍可读取源文件名和编译进程序的诊断文本。例如 iso 的 FILE 型符号含 isotropy.f，.rodata 含指向 ../source/isotropy.f 第 68 行的报错文本。这些线索可以辅助定位对应源文件。想逐字节取得原始 Fortran，需要源码文本事先嵌入二进制，或取得单独发布的同一版本源码包。DWARF 可以选择嵌入源码文本，也可以只记录文件路径等调试信息。此处发行物中未发现可直接提取的 Fortran 原文。[DWARF 源码嵌入字段](https://dwarfstd.org/issues/180201.1.html)

用 REA 7.0.0 和 GNU binutils 重放检查时，传入冻结的 ZIP、已独立解包的目录和一个尚不存在的 JSON 路径。

~~~sh
python3 -B check_source.py /path/to/iso.zip /path/to/isobyu /new/path/findings.json
~~~
