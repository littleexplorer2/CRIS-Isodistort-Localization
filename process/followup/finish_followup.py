"""Write the follow-up scope notes and a combined SHA-256 manifest."""

from argparse import ArgumentParser
import json
from pathlib import Path
import re

from recover_cold import hash_bytes


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("updated", type=Path)
    args = parser.parse_args()
    original, stage = args.original, args.updated
    followup = stage / "process/followup"
    summary = json.loads((followup / "summary.json").read_text(encoding="utf8"))
    counts = summary["recovered_by_method"]
    completed = summary["recovered"]
    unresolved = summary["unresolved"]
    total = summary["total_elf_pseudocode"]
    status = (
        "当前 9,515 个地址均有 WSL 本轮取得的静态伪代码。"
        if not unresolved else
        f"当前 {total:,} 个地址有 WSL 本轮取得的静态伪代码，"
        f"其余 {unresolved} 个地址的归档条目和伪代码指纹留空。"
    )
    line = (
        f"五个 ELF 有 **9,515** 个不同的 FUNC/IFUNC 定义地址。"
        f"第一阶段取得 **9,229** 个地址的伪代码，续查此前的 286 个地址后新增 **{completed}** 个。"
        f"{status} 第一阶段还列出 187 个符号表外的 Ghidra 入口。"
    )
    p = stage / "results/README.md"
    doc = (original / "results/README.md").read_text(encoding="utf8")
    doc, n = re.subn(r"^五个 ELF 中，逐项核验的 FUNC/IFUNC[^\n]+", lambda _: line, doc, count=1, flags=re.M)
    assert n == 1
    advert = (
        "用文本编辑器打开函数索引，按 ELF 名称、函数名或十六进制地址查找。"
        "archive_member 指向归档内对应的伪代码。每个地址保留实际方法、静态状态和指纹。"
        "冷片段按 ELF 符号和可执行字节范围生成，涉及主函数的入参寄存器仍须结合调用处解读。"
        "[函数索引](function-index.tsv) · [代码归档](native-code.zip) · [覆盖清单](coverage.json) "
        "· [286 项续查的证据及边界](../process/followup/README.md)"
    )
    doc, n = re.subn(r"^用文本编辑器打开 [^\n]+", lambda _: advert, doc, count=1, flags=re.M)
    assert n == 1
    doc = doc.replace(
        "定向补跑保留了 MAIN__ 与 find_symmetry5_ 原有的类型推断告警。",
        "FINDSYM 的 find_symmetry5_ 和 COMSUBS 的 MAIN__ 仍有类型传播告警。",
    )
    doc = doc.replace(
        "静态索引用汇编记录该路径。",
        "续查的语义补证另见 FMA4 的过程记录。",
    )
    source_paragraph = (
        "\n## 原始 Fortran 代码\n\n"
        "官方 ZIP 的 25 个成员均已核对。五个 ELF 含符号表，iso 可定位 228 个 Fortran 文件符号及部分路径或行号诊断，"
        "发行包未找到 .f、.f90 等 Fortran 正文、源码嵌入节或独立调试伴随文件。"
        "本轮伪代码从机器指令和控制流生成，运行探针用来独立核对选定路径。"
        "原始文本的直接读取依赖同版源码文件或实际包含正文的嵌入节。"
        "[源码核查](../process/followup/source/README.md) · [BYU Linux 发行说明](https://iso.byu.edu/isolinux.php) "
        "· [DWARF 的可选源码字段](https://dwarfstd.org/issues/180201.1.html)\n"
    )
    doc = doc.replace("\n[本轮过程、复现命令与指纹]", source_paragraph + "\n[本轮过程、复现命令与指纹]")
    p.write_text(doc, encoding="utf8")

    initial_process = (original / "process/README.md").read_text(encoding="utf8")
    updated_process = initial_process.replace(
        "这里保存 2026-12-08 这一轮生成的研究过程。",
        "这里保存 2026-12-08 这一轮及 286 个剩余地址续查的研究过程。",
    ).replace(
        "- [SHA256SUMS]",
        "- [followup](followup/README.md) 保存 286 项按地址补做的过程及源码溯源检查。\n- [SHA256SUMS]",
    )
    (stage / "process/README.md").write_text(updated_process, encoding="utf8")
    mcount_keys = [k for k in counts if "mcount" in k or "conditional" in k or "lock" in k]
    mcount = sum(counts[k] for k in mcount_keys)
    remaining = (
        "五个 _dl_mcount 入口从原字节恢复了包含条件 LOCK 的伪代码。"
        "共享指令中的一次更新及分支目标记录在单独的核验证据中。"
        if mcount == 5 else
        "最后检查了五个 _dl_mcount 入口的共享 LOCK 指令。"
        f"其中 {mcount} 个取得通过核对的输出，未通过的入口留空。"
    )

    report = f"""# 286 个 ELF 地址的续查

WSL 原生路径中的同版 ELF 和初始化 Ghidra checkpoint 用于续查。地址与大小由 ELF 符号表给出，机器字节由可执行 PT_LOAD 区间独立映射。共复核 {summary['initial_gaps']} 个入口，取得 {completed} 个新结果，尚缺 {unresolved} 个。第一阶段的 9,229 个地址保持原产物 SHA-256。[续查逐项结果](outcomes.json) · [最终覆盖](../../results/coverage.json)

## 各类结果

- **{counts.get('ghidra_elf_cold_pseudocode',0)} 个精确冷片段。** 常规 REA 会把这些地址中的选定对照解析到所属的热函数。新建私有 Ghidra Program 副本后，在 ELF 起止范围内恢复片段，逐项核对载入字节与反编译入口，并拒收包含区间外 p-code 的结果。伪代码可能引用热入口留下的寄存器值，独立函数 ABI 需要调用处的证据。[Ghidra 过程](cold) · [边界脚本](RecoverCold.java)
- **{counts.get('exact_cold_tail_pseudocode',0)} 个显式回跳片段。** 五个常数分支把 256 写入 EAX，然后跳回热区。另五个片段按无符号规则累加每个记录中至少为 2 的值，同时更新 32 位计数。32 位计数和 64 位累积量按各自位宽取模。循环在下一指针读到零时终止，保留最终 TEST 的标志和热区跳转目的地。已把精确字节、GNU 指令边界及回跳地址相互核对，并验证了重定位和指令变化的对照。语句适用于正常内存访问的片段执行。[回跳证据](cold-tails/summary.json) · [Intel 指令集手册](https://www.intel.com/content/www/us/en/developer/articles/technical/intel-sdm.html)
- **{counts.get('kuna_fma4_pseudocode',0)} 个 FMA4 函数。** 在私有 SLEIGH 配置中补齐 AMD 四操作数标量指令语义，用 Kuna 反编译。所有 1,213 条相关指令的机器字节和操作数顺序已经与 GNU 反汇编核对。伪代码保留一次融合同步舍入所对应的抽象操作，浮点异常与 MXCSR 状态效应留作边界。此轮为静态复核。[Kuna 与 SLEIGH 记录](fma4/summary.json) · [AMD FMA4 指令手册](https://www.amd.com/content/dam/amd/en/documents/archived-tech-docs/programmer-references/43479.pdf)
- **条件原子更新。** {remaining}

## 复现与证据范围

五个 ELF、数据库与 CRIS 生产求解器均以输入原件管理。续查结果针对编译器冷区和链接运行库。归档与源字节、地址和格式相符的结论来自静态核对。复杂分支的通用行为、浮点环境及并发运行效果没有进行新的原生科学回归。

在原 WSL 工作目录中，可按以下顺序新建输出。冷片段的 Ghidra 环境及路径由脚本记录。FMA4 与分析源文件核查也各自保留可执行脚本。

~~~sh
python3 -B recover_cold.py /path/to/original-wsl-run /path/to/ghidra/support/analyzeHeadless /path/to/new-cold
python3 -B lift_cold_tail.py /path/to/isobyu /path/to/new-cold /path/to/new-cold-tails
~~~

[命令与源码载体核验](source/README.md) · [续查摘要](summary.json)
"""
    report = report.replace("一次融合同步舍入", "只舍入一次的融合运算")
    if (followup / "mcount").exists():
        report = report.replace("单独的核验证据中。", "单独的核验证据中。[条件 LOCK 核验](mcount/summary.json)")
    (followup / "README.md").write_text(report, encoding="utf8")

    manifest = {}
    for line in (original / "process/SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, path = line.split("  ", 1)
        manifest[path] = digest
    for file in stage.rglob("*"):
        if not file.is_file():
            continue
        path = file.relative_to(stage).as_posix()
        if path != "process/SHA256SUMS":
            manifest[path] = hash_bytes(file.read_bytes())
    (stage / "process/SHA256SUMS").write_text(
        "".join(f"{manifest[path]}  {path}\n" for path in sorted(manifest)), encoding="ascii",
    )
    print(len(manifest), "checksums; follow-up total:", total, "pseudocode entries")


if __name__ == "__main__":
    main()
