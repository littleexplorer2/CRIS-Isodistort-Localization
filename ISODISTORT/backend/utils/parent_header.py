"""Format the parent-structure header to match the official ISODISTORT search page."""
from __future__ import annotations

import re
import shlex
from collections.abc import Sequence
from fractions import Fraction
from pathlib import Path

import numpy as np
from pymatgen.core import Element, Structure

_SPECIAL_FRACTIONS: tuple[Fraction, ...] = (
    Fraction(0), Fraction(1, 8), Fraction(1, 6), Fraction(1, 4), Fraction(1, 3),
    Fraction(3, 8), Fraction(1, 2), Fraction(5, 8), Fraction(2, 3), Fraction(3, 4),
    Fraction(5, 6), Fraction(7, 8), Fraction(1),
)
_AXIS_LETTERS = ("x", "y", "z")


def _near_special(value: float, tol: float = 1e-4) -> Fraction | None:
    x = float(value) % 1.0
    if x > 1.0 - tol:
        x = 0.0
    for sp in _SPECIAL_FRACTIONS:
        if abs(x - float(sp)) <= tol or abs(x - float(sp) + 1.0) <= tol:
            return Fraction(0) if sp == 1 else sp
    return None


def format_fixed_coord(value: float) -> str:
    f = _near_special(value)
    if f is None:
        f = Fraction(float(value)).limit_denominator(24)
    return str(f.numerator) if f.denominator == 1 else f"{f.numerator}/{f.denominator}"


def format_wyckoff_site(
    species: str,
    species_index: int,
    multiplicity: int,
    letter: str,
    frac_coords: Sequence[float],
    *,
    label: str | None = None,
    symmform: str | None = None,
    parameters: dict[str, float] | None = None,
) -> str:
    if symmform:
        parts = [p.strip() for p in str(symmform).split(",")]
        if len(parts) != 3:
            raise ValueError(f"invalid Wyckoff symmetry form: {symmform!r}")
        free = [(ax, float((parameters or {})[ax])) for ax in _AXIS_LETTERS if ax in (parameters or {})]
    else:
        parts, free = [], []
        for ax, val in zip(_AXIS_LETTERS, (float(x) for x in frac_coords), strict=True):
            if _near_special(val) is None:
                parts.append(ax)
                free.append((ax, val))
            else:
                parts.append(format_fixed_coord(val))
    name = (label or "").strip() or f"{species}{species_index}"
    body = f"{name} {int(multiplicity)}{letter} ({','.join(parts)})"
    if free:
        body = f"{body}, " + ", ".join(f"{ax}={val: .5f}" for ax, val in free)
    return body


def format_wyckoff_sites(structure: Structure, wyckoff_sites: Sequence[dict]) -> list[str]:
    species_count: dict[str, int] = {}
    lines: list[str] = []
    for _, site in sorted(enumerate(wyckoff_sites), key=lambda it: (int(it[1].get("display_order", it[0])), it[0])):
        sp = str(site["species"])
        species_count[sp] = species_count.get(sp, 0) + 1
        coords = site.get("standard_representative_frac_coords")
        if coords is None:
            coords = structure[int(site["representative_index"])].frac_coords
        label = site.get("display_label")
        lines.append(format_wyckoff_site(
            species=sp, species_index=species_count[sp], multiplicity=int(site["multiplicity"]),
            letter=str(site["wyckoff_letter"]), frac_coords=coords, label=str(label) if label else None,
            symmform=site.get("standard_representative_symmform"), parameters=site.get("standard_representative_parameters"),
        ))
    return lines


def parse_cif_atom_site_rows(cif_path: str | Path) -> list[dict]:
    lines = Path(cif_path).read_text(encoding="utf-8", errors="replace").splitlines()
    rows: list[dict] = []
    idx = 0
    while idx < len(lines):
        if lines[idx].strip().lower() != "loop_":
            idx += 1
            continue
        idx += 1
        tags: list[str] = []
        while idx < len(lines) and (s := lines[idx].strip()).startswith("_"):
            tags.append(s.split(maxsplit=1)[0])
            idx += 1
        lower = [t.lower() for t in tags]
        if "_atom_site_fract_x" not in lower:
            continue
        tokens: list[str] = []
        while idx < len(lines):
            s = lines[idx].strip()
            lo = s.lower()
            if lo == "loop_" or lo.startswith(("data_", "save_")) or s.startswith("_"):
                break
            idx += 1
            if not s or s.startswith("#"):
                continue
            try:
                tokens.extend(shlex.split(s, comments=True, posix=True))
            except ValueError:
                tokens.extend(s.split())
        n = len(tags)
        if n == 0 or len(tokens) < n:
            continue
        ix = {name: i for i, name in enumerate(lower)}
        for start in range(0, len(tokens) - n + 1, n):
            chunk = tokens[start : start + n]
            try:
                frac = (float(chunk[ix["_atom_site_fract_x"]]), float(chunk[ix["_atom_site_fract_y"]]), float(chunk[ix["_atom_site_fract_z"]]))
            except (KeyError, ValueError, IndexError):
                continue
            label = chunk[ix["_atom_site_label"]] if "_atom_site_label" in ix else ""
            typ = chunk[ix["_atom_site_type_symbol"]] if "_atom_site_type_symbol" in ix else label
            rows.append({"label": label, "type_symbol": typ, "frac": frac})
        if rows:
            break
    return rows


def _frac_dist(a: Sequence[float], b: Sequence[float]) -> float:
    d = np.asarray(a, dtype=float) - np.asarray(b, dtype=float)
    d -= np.round(d)
    return float(np.max(np.abs(d)))


def _element_symbol(value: object) -> str | None:
    m = re.match(r"[A-Za-z]+", str(value or "").strip())
    if m is None:
        return None
    letters = m.group(0)
    for w in (2, 1):
        if len(letters) >= w:
            try:
                return Element(letters[:w].capitalize()).symbol
            except ValueError:
                continue
    return None


def _orbit_frac_dist(frac: Sequence[float], structure: Structure, site: dict) -> float | None:
    indices = [int(v) for v in (site.get("equivalent_indices") or ())]
    rep = int(site["representative_index"])
    if rep not in indices:
        indices.append(rep)
    dists = [_frac_dist(frac, structure[i].frac_coords) for i in indices if 0 <= i < len(structure)]
    return min(dists) if dists else None


def format_wyckoff_sites_from_cif(
    cif_path: str | Path,
    structure: Structure,
    wyckoff_sites: Sequence[dict],
    *,
    tol: float = 0.05,
) -> list[str] | None:
    asu = parse_cif_atom_site_rows(cif_path)
    if not asu or not wyckoff_sites:
        return None
    used: set[int] = set()
    lines: list[str] = []
    matched: list[tuple[int, str]] = []
    species_count: dict[str, int] = {}
    for atom in asu:
        atom_sp = _element_symbol(atom.get("type_symbol") or atom.get("label"))
        if atom_sp is None:
            continue
        best_i, best_d = None, 1e9
        for i, site in enumerate(wyckoff_sites):
            if i in used or _element_symbol(site.get("species")) != atom_sp:
                continue
            d = _orbit_frac_dist(atom["frac"], structure, site)
            if d is not None and d < best_d:
                best_i, best_d = i, d
        if best_i is None or best_d > tol:
            continue
        used.add(best_i)
        site = wyckoff_sites[best_i]
        sp = str(site["species"])
        species_count[sp] = species_count.get(sp, 0) + 1
        display = (atom.get("label") or atom.get("type_symbol") or "").strip()
        matched.append((best_i, display))
        coords = site.get("standard_representative_frac_coords")
        if coords is None:
            coords = atom["frac"]
        lines.append(format_wyckoff_site(
            species=sp, species_index=species_count[sp], multiplicity=int(site["multiplicity"]),
            letter=str(site["wyckoff_letter"]), frac_coords=coords, label=display or None,
            symmform=site.get("standard_representative_symmform"), parameters=site.get("standard_representative_parameters"),
        ))
    if len(lines) != len(wyckoff_sites):
        return None
    for order, (site_idx, label) in enumerate(matched):
        wyckoff_sites[site_idx]["display_label"] = label
        wyckoff_sites[site_idx]["display_order"] = order
    return lines


def parent_wyckoff_display(structure: Structure, wyckoff_sites: Sequence[dict], cif_path: str | Path | None = None) -> list[str]:
    if cif_path is not None and Path(cif_path).is_file():
        if from_cif := format_wyckoff_sites_from_cif(cif_path, structure, wyckoff_sites):
            return from_cif
    return format_wyckoff_sites(structure, wyckoff_sites)


def format_parent_header(
    *,
    space_group_number: int,
    space_group_symbol: str,
    schoenflies: str,
    lattice: dict[str, float],
    preferences: str,
    wyckoff_lines: Sequence[str],
    html: bool = False,
) -> str:
    br = "<br>" if html else "\n"
    sg = f"{space_group_number} {space_group_symbol}" + (f" {schoenflies}" if schoenflies else "")
    lat = (
        f"a= {lattice['a']:.5f}, b= {lattice['b']:.5f}, c= {lattice['c']:.5f}, "
        f"alpha= {lattice['alpha']:.5f}, beta= {lattice['beta']:.5f}, gamma= {lattice['gamma']:.5f}"
    )
    return (
        f"Space Group: {sg}{br}"
        f"Lattice parameters: {lat}{br}"
        f"Default space-group preferences: {preferences}{br}"
        f"{(',' + br).join(wyckoff_lines)}"
    )
