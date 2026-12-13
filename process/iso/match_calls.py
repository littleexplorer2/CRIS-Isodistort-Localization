"""Match native return PCs in the frozen ISO trace to x86-64 direct calls."""

from argparse import ArgumentParser
import json
from pathlib import Path
import re
from struct import unpack
import subprocess

from probe_iso import SHA256, digest, require


FUNCTION = re.compile(r"^([0-9a-f]+) <([^>]+)>:$")
DIRECT = re.compile(r"^\s*([0-9a-f]+):\s+(e8(?: [a-f0-9]{2}){4})\s+call")
MATCHES = {
    "trace_gamma": {"main->MAIN__", "MAIN__->isotropy_display_isotropy_",
                    "isotropy_display_isotropy_->get_isotropy_file_"},
    "trace_a_cold": {"get_isotropy_file_->get_isotropy_filename_", "get_isotropy_file_->get_isotropy_",
                     "get_isotropy_->get_isotropy_filename_", "get_isotropy_->is_k_special_",
                     "get_isotropy_->id_subgroup_"},
    "trace_a_warm": {"isotropy_display_isotropy_->get_isotropy_file_",
                     "get_isotropy_file_->get_isotropy_filename_"},
}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("iso", type=Path)
    parser.add_argument("findings", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    require(digest(args.iso) == SHA256, "call sites are tied to the tested ELF")
    findings = json.loads(args.findings.read_text())
    observations = findings["actual_breakpoints"]
    requested = {int(hit[-1], 16) for hits in observations.values() for hit in hits}
    calls = {}
    argv = ["objdump", "-d", "--wide", str(args.iso)]
    with subprocess.Popen(argv, stdout=subprocess.PIPE, text=True) as proc:
        caller = None
        for line in proc.stdout:
            label = FUNCTION.match(line)
            if label:
                caller = label.group(2)
            match = DIRECT.match(line)
            if match:
                site = int(match.group(1), 16)
                return_pc = site + 5
                if return_pc not in requested:
                    continue
                instruction = bytes.fromhex(match.group(2))
                calls[return_pc] = {
                    "caller": caller, "address": f"{site:#x}", "instruction": instruction.hex(" "),
                    "return_pc": f"{return_pc:#x}", "target": return_pc + unpack("<i", instruction[1:])[0],
                }
        require(proc.wait() == 0, "objdump failed")
    traces = {}
    for case, hits in observations.items():
        trace = []
        for leaf, pc, return_pc in hits:
            site = calls[int(return_pc, 16)]
            require(site["target"] == int(pc, 16), f"{case} {leaf}: direct call target mismatch")
            trace.append({**site, "target": pc, "callee": leaf})
        edges = {f'{edge["caller"]}->{edge["callee"]}' for edge in trace}
        require(MATCHES[case] <= edges, f"{case}: call-chain mismatch")
        traces[case] = trace
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump({"command": argv, "target_sha256": SHA256, "traces": traces}, stream, indent=2)
        stream.write("\n")
    print(sum(map(len, traces.values())), "entry hits matched to exact call bytes")


if __name__ == "__main__":
    main()
