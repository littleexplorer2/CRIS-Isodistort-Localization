#!/usr/bin/env bash
# Usage: bash reproduce-large-functions.sh /path/to/isobyu /path/to/existing/work [target:address ...]
set -euo pipefail
source_root="$(realpath -e -- "$1")"
work="$(realpath -e -- "$2")"
out="$work/alternate"
mkdir -p -- "$out"
export REA_GHIDRA_CHECKPOINT_DIR="$work/ghidra-checkpoints"
export REA_GHIDRA_DECOMPILE_MAX_PAYLOAD_MIB=256
export REA_GHIDRA_DECOMPILE_TIMEOUT_SECONDS=290
shift 2
if [ "$#" -eq 0 ]; then set -- iso:0x401955 findsym:0x427eea comsubs:0x401f30; fi
for item; do
    target="${item%%:*}"
    address="${item#*:}"
    evidence="$out/$target-$address-ghidra256"
    test ! -e "$evidence.json"
    rc=0
    timeout --signal=TERM --kill-after=15s 360s rea decompile "$source_root/$target" "$address" \
        --provider ghidra --detail summary --evidence_output "$evidence.bundle.json" --timings --json \
        > "$evidence.json" 2> "$evidence.stderr" || rc=$?
    printf '%s %s %s exit=%s\n' "$(date -u +%FT%TZ)" "$target" "$address" "$rc"
done
