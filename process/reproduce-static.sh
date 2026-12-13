#!/usr/bin/env bash
# Usage: bash reproduce-static.sh /absolute/path/to/isobyu /absolute/new/work-directory
set -euo pipefail
umask 077
source_root="$(realpath -e -- "$1")"
work="$2"
mkdir -- "$work"
work="$(realpath -e -- "$work")"
mkdir -- "$work/decompiled" "$work/ghidra-checkpoints" "$work/logs"
export REA_GHIDRA_CHECKPOINT_DIR="$work/ghidra-checkpoints"
export REA_GHIDRA_STARTUP_TIMEOUT_MS=600000
for binary in iso findsym findsym_cifinput smodes comsubs; do
    target="$source_root/$binary"
    readelf -h -l -n "$target" > "$work/logs/$binary.elf.txt"
    readelf --wide --syms "$target" > "$work/$binary.readelf-symbols.txt"
    status=0
    rea decompile-all "$target" --provider ghidra --output "$work/decompiled/$binary" --timings --json \
        > "$work/$binary.export.json" 2> "$work/logs/$binary.rea-decompile.stderr" || status=$?
    printf '%s %s exit=%s\n' "$(date -u +%FT%TZ)" "$binary" "$status"
    if [ "$status" != 0 ]; then exit "$status"; fi
done
