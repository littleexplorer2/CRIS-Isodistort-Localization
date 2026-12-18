#!/usr/bin/env bash
# Usage: FC=gfortran bash build.sh [build-directory] [checked|release]
set -euo pipefail
root="$(cd -- "$(dirname -- "$0")" && pwd)"
destination="${1:-$root/build}"
configuration="${2:-checked}"
compiler="${FC:-gfortran}"
case "$configuration" in
    checked) flags=(-O0 -g -fcheck=all -fbacktrace) ;;
    release) flags=(-O2) ;;
    *) printf 'Unknown build configuration %s\n' "$configuration" >&2; exit 2 ;;
esac
mkdir -p -- "$destination"
destination="$(realpath -e -- "$destination")"
"$compiler" -std=f2008 -pedantic -Wall -Wextra -Werror "${flags[@]}" -J "$destination" -I "$destination" \
    "$root/src/hall_catalog_data.f90" "$root/src/iso_exact.f90" "$root/src/irrep_catalog.f90" "$root/src/phase_lattice.f90" \
    "$root/src/subgroups.f90" "$root/src/setting_math.f90" \
    "$root/src/standard_identification.f90" "$root/src/main.f90" -o "$destination/iso_subgroup"
printf '%s\n' "$destination/iso_subgroup"
