"""Compile a private x86-64 SLEIGH overlay for the FMA4 scalar forms in scope."""

from argparse import ArgumentParser
from hashlib import file_digest
import json
from pathlib import Path
import shutil
import subprocess


SOURCE = "https://www.amd.com/content/dam/amd/en/documents/archived-tech-docs/programmer-references/43479.pdf"
# AMD 43479 Rev 3.04 FMA4 scalar double encoding (VEX.66.0F3A /r /is4).
OPERATIONS = {"VFMADDSD": (0x6b, "add"), "VFMSUBSD": (0x6f, "sub"), "VFNMADDSD": (0x7b, "negmul_add")}


def digest(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("ghidra", type=Path)
    parser.add_argument("output", type=Path, help="new local specs directory")
    options = parser.parse_args()
    parent = options.ghidra.resolve(strict=True)
    src = parent / "Ghidra/Processors/x86/data/languages"
    compiler = parent / "Ghidra/Features/Decompiler/os/linux_x86_64/sleigh"
    out = options.output.resolve()
    copied = out / "x86/data/languages"
    if out.exists():
        raise FileExistsError(out)
    shutil.copytree(src, copied)
    blocks = []
    for mnemonic, (opcode, userop) in OPERATIONS.items():
        op = f"amd_fma4_{userop}_f64"
        blocks.append(f"define pcodeop {op};")
        for w in (0, 1):
            b, c = ("XmmReg2_m64", "Xmm_imm8_7_4") if w == 0 else ("Xmm_imm8_7_4", "XmmReg2_m64")
            blocks += [
                f":{mnemonic} XmmReg1, vexVVVV_XmmReg, {b}, {c} is $(VEX_NDS) & $(VEX_L128) & $(VEX_PRE_66) "
                f"& $(VEX_0F3A) & $(VEX_W{w}) & vexVVVV_XmmReg; byte={opcode:#x}; "
                "(XmmReg1 & ZmmReg1) ... & XmmReg2_m64; Xmm_imm8_7_4",
                "{",
                f"    local scalar:8 = {op}(vexVVVV_XmmReg[0,64], {b}[0,64], {c}[0,64]);",
                "    ZmmReg1 = zext(scalar);",
                "}",
            ]
    overlay = copied / "amd-fma4-overlay.sinc"
    overlay.write_text("\n".join(blocks) + "\n", encoding="ascii")
    spec = copied / "x86-64.slaspec"
    original = spec.read_text(encoding="ascii")
    anchor = '@include "fma.sinc"'
    if original.count(anchor) != 1:
        raise ValueError("Installed language structure changed")
    spec.write_text(original.replace(anchor, anchor + '\n@include "amd-fma4-overlay.sinc"'), encoding="ascii")
    output = copied / "x86-64.sla"
    process = subprocess.run([str(compiler), str(spec), str(output)], capture_output=True, text=True, timeout=120)
    (out / "build.log").write_text(process.stdout + process.stderr)
    process.check_returncode()
    (out / "build.json").write_text(json.dumps({"amd_reference": SOURCE,
        "constructor_source": overlay.name, "constructor_sha256": digest(overlay),
        "installed_stock_sla_sha256": digest(src / "x86-64.sla"), "compiled_sla_sha256": digest(output),
        "sleigh_compiler_sha256": digest(compiler), "fusion_contract": "opaque f64 operation with one fused rounding and scalar result zero-extended",
        "unmodeled": ["floating-point exceptions and MXCSR status side effects"], "compiler": str(compiler)}, indent=2) + "\n")
    print((out / "build.json").read_text(), end="")


if __name__ == "__main__":
    main()
