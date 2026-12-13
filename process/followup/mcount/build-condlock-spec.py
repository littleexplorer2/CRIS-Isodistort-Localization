"""Compile the analysis-only conditional LOCK fusion into a private SLEIGH tree."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("ghidra", type=Path)
    parser.add_argument("output", type=Path, help="new specs directory")
    args = parser.parse_args()
    installed = args.ghidra.resolve(strict=True)
    source = installed / "Ghidra/Processors/x86/data/languages"
    compiler = installed / "Ghidra/Features/Decompiler/os/linux_x86_64/sleigh"
    base = args.output.resolve()
    path = base / "x86/data/languages"
    if base.exists():
        raise FileExistsError(base)
    shutil.copytree(source, path)
    with (path / "x86-64.slaspec").open("a", encoding="ascii") as stream:
        stream.write('\nwith : lockprefx=0 {\n@include "x86-condlock-overlay.sinc"\n}\n')
    overlay = Path(__file__).resolve().with_name("x86-condlock-overlay.sinc")
    shutil.copyfile(overlay, path / overlay.name)
    result = subprocess.run([str(compiler), str(path / "x86-64.slaspec"), str(path / "x86-64.sla")],
                            capture_output=True, timeout=120)
    (base / "build.log").write_bytes(result.stdout + result.stderr)
    result.check_returncode()
    record = {
        "instruction_manuals": [
            "https://www.scs.stanford.edu/~zyedidia/docs/x86/amd-manual-v3.pdf#page=226",
            "https://www.scs.stanford.edu/~zyedidia/docs/x86/amd-manual-v3.pdf#page=400",
        ],
        "scope": "JZ +1 over the LOCK prefix of four observed INC32 and XADD32 forms",
        "semantics": "one fetch-add on either path, with LOCK atomicity unless original ZF=1; both paths join at the next instruction",
        "assumptions": "long mode and ordinary accessible memory, no external entry into fused instruction interiors",
        "constructor_sha256": digest(overlay),
        "stock_sla_sha256": digest(source / "x86-64.sla"),
        "compiled_sla_sha256": digest(path / "x86-64.sla"),
        "compiler_sha256": digest(compiler),
    }
    (base / "build.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
