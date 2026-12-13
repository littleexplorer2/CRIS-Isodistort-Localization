"""Write ISODISTORT-style CIF (header, subgroup setting, iso_* loops)."""
from __future__ import annotations

import re
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import TYPE_CHECKING, Any

import numpy as np
from pymatgen.core import PeriodicSite, Structure
from pymatgen.core.operations import SymmOp
from pymatgen.symmetry.groups import SpaceGroup

from backend.tables.spacegroup_meta import hall_for_number
from backend.utils.config_loader import get_config
from backend.utils.parent_header import format_fixed_coord, format_wyckoff_sites
from backend.utils.schoenflies import hm_symbol, schoenflies_symbol
from backend.wrappers import SubgroupInfo

if TYPE_CHECKING:
    from .distortion_formats import SubgroupExportSpec

_ISO_AUTHORS = (
    "# Harold T. Stokes, Branton J. Campbell, David Tanner, Dorian M. Hatch",
    "# Brigham Young University, Provo, Utah, USA",
)
_PREFERENCES = "monoclinic axes a(b)c, monoclinic cell choice 1, orthorhombic axes abc, origin choice 2, hexagonal axes, SSG standard setting"

# ISODISTORT 6.12 uses 1992 HM extended names (space-group metadata, not per-material answers).
_HM_FULL_1992 = {
    2: "P -1", 4: "P 1 21 1", 5: "C 1 2 1", 6: "P 1 m 1", 7: "P 1 c 1", 8: "C 1 m 1",
    10: "P 1 2/m 1", 11: "P 1 21/m 1", 12: "C 1 2/m 1", 13: "P 1 2/c 1", 14: "P 1 21/c 1", 15: "C 1 2/c 1",
    17: "P 2 2 21", 19: "P 21 21 21", 20: "C 2 2 21", 22: "F 2 2 2", 23: "I 2 2 2", 24: "I 21 21 21",
    25: "P m m 2", 26: "P m c 21", 28: "P m a 2", 30: "P n c 2", 31: "P m n 21", 36: "C m c 21",
    38: "A m m 2", 39: "A b m 2", 40: "A b a 2", 42: "F m m 2", 43: "F d d 2", 44: "I m m 2", 46: "I m a 2",
    47: "P 2/m 2/m 2/m", 48: "P 2/n 2/n 2/n (origin choice 2)", 49: "P 2/c 2/c 2/m", 50: "P 2/b 2/a 2/n (origin choice 2)",
    51: "P 21/m 2/m 2/a", 53: "P 2/m 2/n 21/a", 55: "P 21/b 21/a 2/m", 56: "P 21/c 21/c 2/n",
    58: "P 21/n 21/n 2/m", 59: "P 21/m 21/m 2/n (origin choice 2)", 62: "P 21/n 21/m 21/a",
    63: "C 2/m 2/c 21/m", 64: "C 2/m 2/c 21/a", 65: "C 2/m 2/m 2/m", 66: "C 2/c 2/c 2/m",
    67: "C 2/m 2/m 2/a", 68: "C 2/c 2/c 2/a (origin choice 2)", 69: "F 2/m 2/m 2/m", 70: "F 2/d 2/d 2/d (origin choice 2)",
    71: "I 2/m 2/m 2/m", 72: "I 2/b 2/a 2/m", 73: "I 21/b 21/c 21/a", 74: "I 21/m 21/m 21/a",
    76: "P 41", 82: "I -4", 91: "P 41 2 2", 92: "P 41 21 2", 99: "P 4 m m", 105: "P 42 m c", 107: "I 4 m m",
    115: "P -4 m 2", 119: "I -4 m 2", 120: "I -4 c 2", 121: "I -4 2 m", 122: "I -4 2 d",
    123: "P 4/m 2/m 2/m", 125: "P 4/n 2/b 2/m (origin choice 2)", 127: "P 4/m 21/b 2/m", 129: "P 4/n 21/m 2/m (origin choice 2)",
    131: "P 42/m 2/m 2/c", 132: "P 42/m 2/c 2/m", 134: "P 42/n 2/n 2/m (origin choice 2)", 136: "P 42/m 21/n 2/m",
    137: "P 42/n 21/m 2/c (origin choice 2)", 138: "P 42/n 21/c 2/m (origin choice 2)",
    139: "I 4/m 2/m 2/m", 140: "I 4/m 2/c 2/m", 141: "I 41/a 2/m 2/d (origin choice 2)", 142: "I 41/a 2/c 2/d (origin choice 2)",
}

_WYCKOFF_TABLES: dict[int, tuple[tuple[str, int, np.ndarray], ...]] = {
    67: (("a", 4, np.array([0.25, 0.0, 0.0])), ("b", 4, np.array([0.25, 0.0, 0.5])), ("c", 4, np.array([0.0, 0.0, 0.0])),
         ("d", 4, np.array([0.0, 0.0, 0.5])), ("e", 4, np.array([0.25, 0.25, 0.0])), ("f", 4, np.array([0.25, 0.25, 0.5])), ("g", 4, np.array([0.0, 0.25, 0.25]))),
    69: (("a", 4, np.array([0.0, 0.0, 0.0])), ("f", 8, np.array([0.25, 0.25, 0.25])), ("i", 8, np.array([0.0, 0.0, 0.25]))),
    71: (("a", 2, np.array([0.0, 0.0, 0.0])), ("i", 4, np.array([0.0, 0.0, 0.25])), ("j", 4, np.array([0.5, 0.0, 0.25]))),
    99: (("a", 1, np.array([0.0, 0.0, 0.0])), ("b", 1, np.array([0.5, 0.5, 0.0])), ("c", 2, np.array([0.5, 0.0, 0.0]))),
    107: (("a", 2, np.array([0.0, 0.0, 0.0])), ("b", 4, np.array([0.0, 0.5, 0.0]))),
    123: (("a", 1, np.array([0.0, 0.0, 0.0])), ("d", 1, np.array([0.5, 0.5, 0.5])), ("g", 2, np.array([0.0, 0.0, 0.25])),
          ("h", 2, np.array([0.5, 0.5, 0.25])), ("i", 4, np.array([0.0, 0.5, 0.25]))),
    129: (("a", 2, np.array([0.75, 0.25, 0.0])), ("b", 2, np.array([0.75, 0.25, 0.5])), ("c", 2, np.array([0.25, 0.25, 0.25]))),
    139: (("a", 2, np.array([0.0, 0.0, 0.0])), ("b", 2, np.array([0.0, 0.0, 0.5])), ("c", 4, np.array([0.0, 0.5, 0.0])),
          ("d", 4, np.array([0.0, 0.5, 0.25])), ("e", 4, np.array([0.0, 0.0, 0.25]))),
}
_FREE_WYCKOFF_LETTERS = {67: {"n", "g"}, 69: {"i", "g", "h"}, 71: {"i", "j"}, 99: {"a", "b", "c"}, 107: {"a", "b"}, 123: {"g", "h", "i"}, 129: {"c"}, 139: {"e"}}


@dataclass
class _Setting:
    int_number: int
    symbol: str
    full_symbol: str
    symmetry_ops: list
    hall: str


_SITES_CACHE_STACK: list[dict[tuple[int, int, bool], tuple[_Setting, Structure, list[dict], np.ndarray]]] = []


def render_isodistort_cif(structure: Structure, spec: SubgroupExportSpec | None = None) -> str:
    """Return CIF text in the official ISODISTORT layout."""
    if spec is None:
        return _render_p1(structure, SubgroupInfo(index=0, space_group_number=1, space_group_symbol="P1"))
    return _render(spec, spec.cif_structure or spec.structure, force_p1=False)


def _render_p1(structure: Structure, sg: SubgroupInfo) -> str:
    from .distortion_formats import SubgroupExportSpec  # noqa: PLC0415

    return _render(SubgroupExportSpec(subgroup=sg, structure=structure), structure, force_p1=True)


def _render(spec: Any, structure: Structure, *, force_p1: bool) -> str:
    if getattr(spec, "strain_data", None) is not None:
        from .distortion_formats import resolve_strained_export_structure  # noqa: PLC0415

        structure = resolve_strained_export_structure(spec)
    sg = spec.subgroup
    setting, shifted, sites, origin_shift = _validated_subgroup_sites(spec, structure, force_p1=force_p1)
    lat = shifted.lattice
    elements = list(dict.fromkeys(str(s["element"]) for s in sites)) or list(dict.fromkeys(s.species_string for s in shifted))
    lines = [
        *_header_comments(spec, force_p1=force_p1), "", "data_isodistort-output", "",
        f"_cell_length_a     {_f5(lat.a)}", f"_cell_length_b     {_f5(lat.b)}", f"_cell_length_c     {_f5(lat.c)}",
        f"_cell_angle_alpha  {_f5(lat.alpha)}", f"_cell_angle_beta   {_f5(lat.beta)}", f"_cell_angle_gamma  {_f5(lat.gamma)}",
        f"_cell_volume       {_f5(lat.volume)}", "",
        f'_symmetry_space_group_name_H-M "{_hm_full(setting, sg)}"',
        f"_symmetry_Int_Tables_number {setting.int_number}",
        f"_space_group.reference_setting '{setting.hall}'",
        "_space_group.transform_Pp_abc a,b,c;0,0,0", "",
        *_symop_loop(setting.symmetry_ops), "",
        "loop_", "_atom_type_symbol", *(f"{el:<4s}" for el in elements), "",
        *_atom_site_loop(sites), "",
        *_iso_mode_loops(spec, sites),
        *_parent_cell_block(spec, origin_shift), "",
        "# end of structure file", "# end of cif", "",
    ]
    return "\n".join(lines)


def _subgroup_sites(spec: Any, structure: Structure, *, force_p1: bool = False) -> tuple[_Setting, Structure, list[dict], np.ndarray]:
    sg = spec.subgroup
    setting = _setting(sg, force_p1=force_p1)
    origin_hint = None
    if not force_p1 and sg.basis_vectors and len(sg.basis_vectors) == 3:
        try:
            origin_hint = -np.asarray(sg.origin, dtype=float) @ np.linalg.inv(np.asarray(sg.basis_vectors, dtype=float))
        except (ValueError, np.linalg.LinAlgError):
            pass
    shifted, origin_shift = _apply_origin_choice(structure, setting, origin_hint)
    return setting, shifted, _asymmetric_sites(shifted, setting, spec, origin_shift), origin_shift


def _validated_subgroup_sites(spec: Any, structure: Structure, *, force_p1: bool = False) -> tuple[_Setting, Structure, list[dict], np.ndarray]:
    cache = _SITES_CACHE_STACK[-1] if _SITES_CACHE_STACK else None
    key = (id(spec), id(structure), bool(force_p1))
    if cache is not None and key in cache:
        return cache[key]
    if getattr(spec, "displacive_data", None) is None:
        result = _subgroup_sites(spec, structure, force_p1=force_p1)
    else:
        setting, origin_shift = _setting(spec.subgroup, force_p1=force_p1), np.zeros(3, dtype=float)
        sites = _asymmetric_sites(structure, setting, spec, origin_shift)
        result = (setting, structure, sites, origin_shift)
        _validate_displacive_writer_frame(spec, setting, sites, origin_shift)
    if cache is not None:
        cache[key] = result
    return result


def _setting(sg: SubgroupInfo, *, force_p1: bool) -> _Setting:
    if force_p1 or sg.space_group_number in (0, 1):
        return _Setting(1, "P1", "P1", [SymmOp.from_rotation_and_translation(np.eye(3), np.zeros(3))], "001:P 1")
    number = int(sg.space_group_number)
    symbol = hm_symbol(number) or (sg.space_group_symbol or "").strip() or str(number)
    hall_n, hall = hall_for_number(number)
    ops = _ops_from_hall(hall_n) or _normalized_ops(list(_pymatgen_space_group(sg).symmetry_ops))
    return _Setting(number, symbol, _HM_FULL_1992.get(number, ""), ops, hall)


def _pymatgen_space_group(sg: SubgroupInfo) -> SpaceGroup:
    symbol = (sg.space_group_symbol or "").strip()
    if symbol:
        try:
            return SpaceGroup(symbol.split()[0])
        except (ValueError, KeyError, TypeError):
            pass
    return SpaceGroup.from_int_number(int(sg.space_group_number))


def _ops_from_hall(hall_number: int) -> list[SymmOp]:
    if hall_number <= 0:
        return []
    try:
        from spglib import get_symmetry_from_database  # noqa: PLC0415
    except ImportError:
        return []
    data = get_symmetry_from_database(int(hall_number))
    return _dedup_and_order_ops((_wrapped_op(np.asarray(r, dtype=float), np.asarray(t, dtype=float)) for r, t in zip(data["rotations"], data["translations"], strict=False)))


def _wrapped_op(rot: np.ndarray, trans: np.ndarray) -> SymmOp:
    t = np.mod(np.asarray(trans, dtype=float), 1.0)
    return SymmOp.from_rotation_and_translation(rot, np.where(t > 1.0 - 1e-8, 0.0, t))


def _normalized_ops(ops: Sequence) -> list[SymmOp]:
    return _dedup_and_order_ops((_wrapped_op(op.rotation_matrix, op.translation_vector) for op in ops))


def _dedup_and_order_ops(ops) -> list[SymmOp]:
    out, seen = [], set()
    for op in ops:
        k = _xyz(op)
        if k not in seen:
            seen.add(k)
            out.append(op)
    return _order_ops(out)


def _order_ops(ops: Sequence[SymmOp]) -> list[SymmOp]:
    ident, prim, centered = [], [], []
    for op in ops:
        expr = _xyz(op)
        if expr == "x,y,z":
            ident.append(op)
        elif "," in expr and ("y+1/2" in expr.split(",")[1] or "y-1/2" in expr.split(",")[1]):
            centered.append(op)
        else:
            prim.append(op)
    return ident + prim + centered


def _hm_full(setting: _Setting, sg: SubgroupInfo) -> str:
    if setting.int_number in _HM_FULL_1992:
        return _HM_FULL_1992[setting.int_number]
    if setting.full_symbol:
        return setting.full_symbol
    try:
        pmg = SpaceGroup.from_int_number(int(setting.int_number))
        if spaced := _space_hm_symbol(pmg.full_symbol or pmg.symbol):
            return spaced
    except (ValueError, KeyError, TypeError):
        pass
    return _space_hm_symbol((sg.space_group_symbol or setting.symbol or "").strip()) or setting.symbol


def _space_hm_symbol(raw: str) -> str:
    text = re.sub(r"\s+", "", raw or "")
    if not text:
        return ""
    if text in {"P-1", "P1bar", "P\\bar{1}"}:
        return "P -1"
    rest = re.sub(r"(\d)_(\d)", r"\1\2", text[1:])
    parts = re.findall(r"-?\d+(?:/[A-Za-z])?|[A-Za-z]", rest)
    return " ".join([text[0], *parts])


def _ops_arrays(ops: Sequence) -> tuple[np.ndarray, np.ndarray]:
    rots = np.asarray([op.rotation_matrix for op in ops], dtype=float)
    trs = np.asarray([op.translation_vector for op in ops], dtype=float)
    return rots, trs


def _apply_origin_choice(structure: Structure, setting: _Setting, origin_hint: Sequence[float] | None = None) -> tuple[Structure, np.ndarray]:
    if setting.int_number <= 1 or len(structure) == 0:
        return structure, np.zeros(3)
    ops = list(setting.symmetry_ops)
    species = [s.species_string for s in structure]
    best_shift, best_score, preferred = np.zeros(3), None, None
    shifts = [np.array([dx, dy, dz], dtype=float) / 4.0 for dx in range(4) for dy in range(4) for dz in range(4)]
    if origin_hint is not None and len(origin_hint) == 3:
        preferred = np.mod(np.asarray(origin_hint, dtype=float), 1.0)
        for cand in (preferred, -preferred):
            sh = np.mod(cand, 1.0)
            if not any(np.allclose(sh, old) for old in shifts):
                shifts.append(sh)
    for shift in shifts:
        coords = np.mod(structure.frac_coords + shift, 1.0)
        invalid = _count_invalid_images(coords, species, ops)
        if best_score is not None and invalid > best_score[0]:
            continue
        sh_mag = float(np.linalg.norm(shift))
        score = (
            invalid,
            float(np.linalg.norm((shift - preferred) - np.round(shift - preferred))) if preferred is not None else 0.0,
            _count_unique(coords, species, ops),
            -_ita_match_score(setting.int_number, coords, ops),
            -float(np.sum(_half_special_score(coords))),
            0 if sh_mag < 1e-8 else 1,
            float(np.sum(_quarter_score(coords))),
            sh_mag,
        )
        if best_score is None or score < best_score:
            best_score, best_shift = score, shift
    return _with_frac_coords(structure, np.mod(structure.frac_coords + best_shift, 1.0)), best_shift


def _count_invalid_images(coords: np.ndarray, species: Sequence[str], ops, tol: float = 1e-4) -> int:
    groups = {el: np.array([i for i, v in enumerate(species) if v == el]) for el in set(species)}
    invalid = 0
    for op in ops:
        tf = np.mod(coords @ np.asarray(op.rotation_matrix, dtype=float).T + np.asarray(op.translation_vector, dtype=float), 1.0)
        for idx in groups.values():
            delta = tf[idx, None, :] - coords[None, idx, :]
            delta -= np.round(delta)
            invalid += int(np.count_nonzero(~np.any(np.max(np.abs(delta), axis=2) < tol, axis=1)))
    return invalid


def _with_frac_coords(structure: Structure, frac_coords: np.ndarray) -> Structure:
    return Structure.from_sites([
        PeriodicSite(s.species, c, structure.lattice, coords_are_cartesian=False, label=s.label, properties=s.properties)
        for s, c in zip(structure, frac_coords, strict=True)
    ])


def _count_unique(coords: np.ndarray, species: Sequence[str], ops, tol: float = 1e-4) -> int:
    rots, trs = _ops_arrays(ops)
    used, n_unique = [False] * len(coords), 0
    for i, frac in enumerate(coords):
        if used[i]:
            continue
        n_unique += 1
        used[i] = True
        imgs = np.mod(rots @ frac + trs, 1.0)
        for j in range(i + 1, len(coords)):
            if not used[j] and species[j] == species[i]:
                d = np.abs(imgs - coords[j])
                if np.any(np.all(np.minimum(d, 1.0 - d) < tol, axis=1)):
                    used[j] = True
    return n_unique


def _half_special_score(coords: np.ndarray) -> np.ndarray:
    w = _wrap(coords)
    return (np.min(np.abs(w[..., None] - np.array([0.0, 0.5])), axis=-1) < 1e-4).astype(float)


def _quarter_score(coords: np.ndarray) -> np.ndarray:
    return (np.min(np.abs(coords[..., None] - np.array([0.25, 0.75])), axis=-1) < 1e-4).astype(float)


def _ita_match_score(sg_number: int, coords: np.ndarray, ops) -> float:
    table = _wyckoff_table(sg_number)
    return sum(1.0 for frac in coords if any(_in_orbit(frac, rep, ops) for _, _, rep in table)) if table else 0.0


def _asymmetric_sites(structure: Structure, setting: _Setting, spec: Any, origin_shift: np.ndarray) -> list[dict]:
    ops = list(setting.symmetry_ops)
    unique_idx, orbit_types = [], []
    for i, site in enumerate(structure):
        otype = next((gi + 1 for gi, j in enumerate(unique_idx) if site.species_string == structure[j].species_string and _in_orbit(site.frac_coords, structure[j].frac_coords, ops)), None)
        if otype is None:
            unique_idx.append(i)
            otype = len(unique_idx)
        orbit_types.append(otype)
    stem_order = _stem_appearance_order(structure)
    spglib_letters = _spglib_wyckoff_letters(structure, setting.int_number, orbit_types=orbit_types)
    has_table = bool(_wyckoff_table(setting.int_number))
    sites = []
    for i in unique_idx:
        frac = _canonical_frac(structure[i].frac_coords, ops, keep_near=structure[i].frac_coords)
        mult = _orbit_size(frac, ops)
        letter = _wyckoff_letter(setting.int_number, frac, mult, ops) if has_table else "?"
        if letter == "?" and spglib_letters and i < len(spglib_letters):
            letter = spglib_letters[i]
        if letter == "?" and setting.int_number == 1:
            letter = "a"
        frac = _snap_wyckoff_rep(setting.int_number, frac, letter, mult, ops)
        sites.append({
            "index": i, "stem": _site_stem(structure[i], frac, spec, origin_shift),
            "element": structure[i].species_string, "multiplicity": mult, "wyckoff": letter,
            "frac": frac, "occupancy": _occupancy(structure[i]), "symmform": _symmform(frac, ops),
        })
    sites.sort(key=lambda r: (stem_order.get(r["stem"], 99), r["wyckoff"], tuple(np.round(r["frac"], 5))))
    counts: dict[str, int] = {}
    for row in sites:
        counts[row["stem"]] = counts.get(row["stem"], 0) + 1
        row["label"] = f"{row['stem']}_{counts[row['stem']]}"
    return sites


def _spglib_wyckoff_letters(structure: Structure, sg_number: int, *, orbit_types: Sequence[int] | None = None) -> list[str] | None:
    if sg_number <= 1 or len(structure) == 0:
        return None
    try:
        from spglib import get_symmetry_dataset  # noqa: PLC0415
    except ImportError:
        return None
    if orbit_types is not None:
        if len(orbit_types) != len(structure):
            return None
        nums = [int(v) for v in orbit_types]
    else:
        try:
            nums = [int(s.specie.Z) for s in structure]
        except (AttributeError, TypeError, ValueError):
            return None
    cell = (_canonical_metric_lattice(sg_number), np.asarray(structure.frac_coords, dtype=float), nums)
    try:
        cfg = get_config()
        hall_n, _ = hall_for_number(sg_number)
        if hall_n <= 0:
            return None
        if getattr(get_symmetry_dataset, "__module__", "").startswith("spglib"):
            from spglib import get_spacegroup  # noqa: PLC0415

            sg_str = get_spacegroup(cell, symprec=cfg.symmetry_cartesian_tolerance_angstrom, angle_tolerance=cfg.symmetry_angle_tolerance_degrees)
            m = re.search(r"\((\d+)\)\s*$", sg_str or "")
            if m is None or int(m.group(1)) != int(sg_number):
                return None
        ds = get_symmetry_dataset(cell, hall_number=hall_n, symprec=cfg.symmetry_cartesian_tolerance_angstrom, angle_tolerance=cfg.symmetry_angle_tolerance_degrees)
    except Exception:  # noqa: BLE001
        return None
    if ds is None or int(getattr(ds, "number", 0) or 0) != int(sg_number) or int(getattr(ds, "hall_number", 0)) != hall_n:
        return None
    tf, sh = np.asarray(ds.transformation_matrix, dtype=float), np.asarray(ds.origin_shift, dtype=float)
    if not (np.allclose(tf, np.eye(3), atol=1e-8, rtol=0) and np.allclose(sh - np.rint(sh), 0, atol=1e-8, rtol=0)):
        return None
    wyckoffs = getattr(ds, "wyckoffs", None)
    return [str(w) for w in wyckoffs] if wyckoffs and len(wyckoffs) == len(structure) else None


def _canonical_metric_lattice(sg_number: int) -> np.ndarray:
    n = int(sg_number)
    if n <= 2:
        return np.array([[1.0, 0.0, 0.0], [0.2, 1.4, 0.0], [0.1, 0.3, 1.9]])
    if n <= 15:
        return np.array([[1.0, 0.0, 0.0], [0.0, 1.4, 0.0], [0.3, 0.0, 1.9]])
    if n <= 74:
        return np.diag([1.0, 1.4, 1.9])
    if n <= 142:
        return np.diag([1.0, 1.0, 1.9])
    if n <= 194:
        return np.array([[1.0, 0.0, 0.0], [-0.5, np.sqrt(3.0) / 2.0, 0.0], [0.0, 0.0, 1.9]])
    return np.eye(3)


def _stem_appearance_order(structure: Structure) -> dict[str, int]:
    order: dict[str, int] = {}
    for site in structure:
        order.setdefault(_label_stem(site.label, site.species_string), len(order))
    return order


def _in_orbit(frac: np.ndarray, other: np.ndarray, ops, tol: float = 1e-4) -> bool:
    if not ops:
        return False
    rots, trs = _ops_arrays(ops)
    d = np.abs(np.mod(rots @ np.asarray(frac, dtype=float) + trs, 1.0) - np.asarray(other, dtype=float))
    return bool(np.any(np.all(np.minimum(d, 1.0 - d) < tol, axis=1)))


def _unique_orbit(frac: np.ndarray, ops, tol: float = 1e-4) -> list[np.ndarray]:
    rots, trs = _ops_arrays(ops)
    imgs = _wrap(rots @ np.asarray(frac, dtype=float) + trs)
    uniq: list[np.ndarray] = []
    for img in imgs:
        if not any(np.all(np.minimum(np.abs(img - q), 1.0 - np.abs(img - q)) < tol) for q in uniq):
            uniq.append(img)
    return uniq


def _orbit_size(frac: np.ndarray, ops, tol: float = 1e-4) -> int:
    return len(_unique_orbit(frac, ops, tol=tol))


def _canonical_frac(frac: np.ndarray, ops, keep_near: np.ndarray | None = None) -> np.ndarray:
    orbit = _unique_orbit(frac, ops)
    near = keep_near if keep_near is not None else frac
    key = lambda p: (-float(np.sum(_half_special_score(p.reshape(1, 3)))), float(np.sum(_quarter_score(p.reshape(1, 3)))),
                     float(np.linalg.norm(np.minimum(np.abs(p - near), 1.0 - np.abs(p - near)))), tuple(np.round(p, 8)))
    return np.array(min(orbit, key=key), dtype=float)


def _wrap(frac: np.ndarray, tol: float = 1e-8) -> np.ndarray:
    out = np.mod(np.asarray(frac, dtype=float), 1.0)
    return np.where(out > 1.0 - tol, 0.0, out)


def _wyckoff_table(sg_number: int) -> tuple:
    return _WYCKOFF_TABLES.get(int(sg_number), ())


def _near(val: float, target: float) -> bool:
    return abs(val - target) < 1e-4


def _xy_00(x: float, y: float) -> bool:
    return _near(x, 0.0) and _near(y, 0.0)


def _xy_05(x: float, y: float) -> bool:
    return (_near(x, 0.0) and _near(y, 0.5)) or (_near(x, 0.5) and _near(y, 0.0))


def _wyckoff_letter(sg_number: int, frac: np.ndarray, multiplicity: int, ops) -> str:
    x, y, z = (float(c) for c in frac)
    if sg_number == 139 and multiplicity == 4:
        if _xy_00(x, y):
            return "e"
        if _xy_05(x, y) and _in_orbit(frac, np.array([0.0, 0.5, 0.25]), ops):
            return "d"
    elif sg_number == 71 and multiplicity == 4:
        if _xy_00(x, y):
            return "i"
        if _xy_05(x, y):
            return "j"
    elif sg_number == 69 and multiplicity == 8 and _xy_00(x, y):
        return "i"
    elif sg_number == 99:
        if multiplicity == 1 and _xy_00(x, y):
            return "a"
        if multiplicity == 1 and _near(x, 0.5) and _near(y, 0.5):
            return "b"
        if multiplicity == 2:
            return "c"
    elif sg_number == 107:
        if multiplicity == 2 and _xy_00(x, y):
            return "a"
        if multiplicity == 4 and _xy_05(x, y):
            return "b"
    elif sg_number == 123:
        if multiplicity == 1 and _xy_00(x, y) and _near(z, 0.0):
            return "a"
        if multiplicity == 1 and _near(x, 0.5) and _near(y, 0.5) and _near(z, 0.5):
            return "d"
        if multiplicity == 2 and _xy_00(x, y):
            return "g"
        if multiplicity == 2 and _near(x, 0.5) and _near(y, 0.5):
            return "h"
        if multiplicity == 4 and _xy_05(x, y):
            return "i"
    elif sg_number == 129 and multiplicity == 2:
        if _near(x, 0.25) and _near(y, 0.25):
            return "c"
        if _near(x, 0.75) and _near(y, 0.25):
            return "a" if (_near(z, 0.0) or _near(z, 1.0)) else "b"
    for letter, mult, rep in _wyckoff_table(sg_number):
        if multiplicity == mult and _site_matches_wyckoff(frac, letter, mult, rep, ops, sg_number):
            return letter
    if sg_number == 67:
        if multiplicity == 8 and abs(y % 0.5 - 0.25) < 1e-4:
            return "n"
        if multiplicity == 16:
            return "o"
    return "a" if sg_number == 1 and multiplicity == 1 else "?"


def _site_matches_wyckoff(frac: np.ndarray, letter: str, multiplicity: int, rep: np.ndarray, ops, sg_number: int) -> bool:
    x, y, _ = (float(c) for c in frac)
    if (sg_number, multiplicity, letter) in {(139, 4, "e"), (71, 4, "i"), (69, 8, "i")}:
        return _xy_00(x, y)
    if (sg_number, multiplicity, letter) == (71, 4, "j"):
        return _xy_05(x, y)
    if sg_number == 123 and letter in {"g", "h", "i"}:
        return _xy_00(x, y) if letter == "g" else ((_near(x, 0.5) and _near(y, 0.5)) if letter == "h" else _xy_05(x, y))
    if sg_number == 129 and letter == "c":
        return _near(x, 0.25) and _near(y, 0.25)
    return _in_orbit(frac, rep, ops)


def _snap_wyckoff_rep(sg_number: int, frac: np.ndarray, letter: str, multiplicity: int, ops) -> np.ndarray:
    if letter in _FREE_WYCKOFF_LETTERS.get(sg_number, set()):
        return frac
    for wy, mult, rep in _wyckoff_table(sg_number):
        if wy == letter and multiplicity == mult and _in_orbit(frac, rep, ops):
            return np.array(rep, dtype=float)
    return frac


def _label_stem(label: str | None, element: str) -> str:
    raw = re.sub(r"[^A-Za-z0-9_]", "", str(label or ""))
    if raw and re.match(r"^[A-Za-z]+\d*$", stripped := re.sub(r"_\d+$", "", raw)):
        return stripped
    return element


def _site_stem(site, frac: np.ndarray, spec: Any, origin_shift: np.ndarray) -> str:
    stem = _label_stem(site.label, site.species_string)
    src_labels = {str(e["display_label"]) for e in (getattr(spec, "parent_wyckoff_sites", None) or []) if e.get("display_label")}
    if re.match(r"^[A-Za-z]+\d+$", stem) and (not src_labels or stem in src_labels):
        return stem
    parent, sg, el = spec.parent_structure, spec.subgroup, site.species_string
    if parent is not None and sg.basis_vectors and len(sg.basis_vectors) == 3:
        try:
            fp = _wrap((frac - origin_shift) @ np.asarray(sg.basis_vectors, dtype=float))
            pnames = _parent_site_names(spec)
            best_i, best_d = None, 1e9
            for i, ps in enumerate(parent):
                if ps.species_string == el:
                    d = np.abs(fp - ps.frac_coords)
                    dist = float(np.max(np.minimum(d, 1.0 - d)))
                    if dist < best_d:
                        best_i, best_d = i, dist
            if best_i is not None and best_d < 0.2:
                return pnames.get(best_i, el)
        except (ValueError, np.linalg.LinAlgError, TypeError):
            return stem
    return stem


def _parent_site_names(spec: Any) -> dict[int, str]:
    parent, wyckoff = spec.parent_structure, spec.parent_wyckoff_sites
    names: dict[int, str] = {}
    if parent is None:
        return names
    counts: dict[str, int] = {}
    if wyckoff:
        for site in wyckoff:
            sp = str(site["species"])
            counts[sp] = counts.get(sp, 0) + 1
            tag = str(site.get("display_label") or f"{sp}{counts[sp]}")
            for idx in site.get("equivalent_indices", [site.get("representative_index")]):
                if idx is not None:
                    names[int(idx)] = tag
        return names
    for i, site in enumerate(parent):
        el = site.species_string
        counts[el] = counts.get(el, 0) + 1
        names[i] = f"{el}{counts[el]}"
    return names


def _occupancy(site) -> float:
    try:
        return float(site.species.num_atoms)
    except (TypeError, ValueError, AttributeError):
        return 1.0


def _symmform(frac: np.ndarray, ops, tol: float = 1e-4) -> str:
    rots, trs = _ops_arrays(ops)
    imgs = _wrap(rots @ np.asarray(frac, dtype=float) + trs)
    d = np.abs(imgs - frac)
    stab = rots[np.all(np.minimum(d, 1.0 - d) < tol, axis=1)]
    free = [all(abs(float(r[ax, ax]) - 1.0) <= 0.5 for r in stab) for ax in range(3)]
    return ",".join(n if f else "0" for n, f in zip(("Dx", "Dy", "Dz"), free, strict=True))


def _header_comments(spec: Any, *, force_p1: bool) -> list[str]:
    sg, parent, psg = spec.subgroup, spec.parent_structure, int(spec.parent_sg or 0)
    psym = spec.parent_symbol or (hm_symbol(psg) if psg else "")
    sch = schoenflies_symbol(psg) if psg else ""
    lines = ["# This file was generated by ISODISTORT, version 6.12.2", *_ISO_AUTHORS, "#"]
    if psg or psym:
        line = f"# Space Group: {psg} {psym}".rstrip()
        lines.append(f"{line}     {sch}" if sch else line)
    lines.append(f"# Default space-group preferences: {_PREFERENCES}")
    if parent is not None:
        pl = parent.lattice
        lines.append(f"# Lattice parameters: a= {_f5(pl.a)}, b= {_f5(pl.b)}, c= {_f5(pl.c)}, alpha= {_f5(pl.alpha)}, beta= {_f5(pl.beta)}, gamma= {_f5(pl.gamma)}")
        if wlines := _parent_wyckoff_comment_lines(spec):
            lines.extend(f"# {item}" for item in wlines)
        else:
            lines.extend(f"# {s.label or s.species_string} ({','.join(_frac_or_float(float(c)) for c in s.frac_coords)})" for s in parent)
    if not force_p1:
        dd = getattr(spec, "displacive_data", None)
        exact_fs = dd is not None and dd.subgroup_identity.context_kind == "exact_fixed_space"
        if inc := _include_distortions_comment(spec):
            lines.append(inc)
        if sg.k_point_label:
            lines.append(f"# {_k_point_comment(sg)}")
        if sg.irrep_label:
            lines.append(f"# {_irrep_comment(sg)}")
        if exact_fs:
            ident = dd.subgroup_identity
            eb = ",".join("(" + ",".join(_fraction_text(v) for v in row) + ")" for row in ident.basis)
            eo = "(" + ",".join(_fraction_text(v) for v in ident.origin) + ")"
            lines.append(f"# Exact fixed-space coupled embedding: {sg.space_group_number} {sg.space_group_symbol}, basis={eb}, origin={eo}, s={sg.size}, i={sg.subgroup_index}")
        else:
            try:
                lines.append(f"# {sg.opd_line_body()}")
            except (TypeError, ValueError, AttributeError):
                from .distortion_formats import subgroup_label  # noqa: PLC0415

                lines.append(f"# {subgroup_label(sg)}  {sg.space_group_number} {sg.space_group_symbol}")
        lines.extend(_order_parameter_comment_lines(spec))
    if spec.note:
        lines.append(f"# {spec.note}")
    return lines


def _include_distortions_comment(spec: Any) -> str:
    names = [str(x).strip().lower() for x in (getattr(spec, "distortion_types", None) or []) if str(x).strip()]
    parts = [k if k != "displacive" else "displacive ALL" for k in ("strain", "displacive", "occupational", "magnetic", "rotational") if k in names] or ["strain", "displacive ALL"]
    return "# Include " + ", ".join(parts) + " distortions"


def _k_point_comment(sg: SubgroupInfo) -> str:
    label = sg.k_point_label or ""
    try:
        from backend.tables.kpoints_official import format_k_point_display  # noqa: PLC0415

        return "k point: " + format_k_point_display(int(sg.parent_sg or 0), label, list(sg.k_parameters or []), list(sg.k_coordinates or []))
    except Exception:  # noqa: BLE001
        coords = ",".join(str(c) for c in (sg.k_coordinates or []))
        return f"k point: {label}" + (f" ({coords})" if coords else "")


def _irrep_comment(sg: SubgroupInfo) -> str:
    label = (sg.irrep_label or "").strip()
    if not label:
        return "IR: "
    tag = _irrep_kovalev_tag(sg)
    return f"IR: {label}, {tag}" if tag else f"IR: {label}"


def _irrep_kovalev_tag(sg: SubgroupInfo) -> str | None:
    try:
        from backend.tables.irreps_cdml import lookup_irrep_kovalev  # noqa: PLC0415
        from backend.tables.kpoints_official import KPOINT_OFFICIAL  # noqa: PLC0415
    except Exception:  # noqa: BLE001
        return None
    parent, kl, ir = int(sg.parent_sg or 0), (sg.k_point_label or "").strip(), (sg.irrep_label or "").strip()
    entry = KPOINT_OFFICIAL.get(parent, {}).get(kl)
    return lookup_irrep_kovalev(ir, k_kovalev=entry[0] if entry else None, parent_sg=parent or None, k_point_label=kl or None)


def _order_parameter_comment_lines(spec: Any) -> list[str]:
    labels, amps, disp, sg, strain = spec.mode_labels or {}, spec.amplitudes or {}, spec.mode_displacements_sc or {}, spec.subgroup, getattr(spec, "strain_data", None)
    if not labels and not disp and strain is None and not (sg and sg.irrep_label):
        return []
    lines = ["# Order parameter values:"]
    if head := _order_parameter_head(spec):
        lines.append(f"#  {head}")
    for key in (list(disp) if disp else list(labels)):
        pretty = labels.get(key, key)
        m = re.search(r"(\[[^\]]+:[^\]]+:dsp\][^\s:]*(?:\([^)]*\))?)", pretty) or re.search(r"(\[[^\]]+\].*)$", pretty)
        lines.append(f"#     {m.group(1) if m else pretty}:  {_f5(float(amps.get(key, 0.0)))}")
    if strain is not None:
        lines.extend(f"#     {label}:  {_f5(amp)}" for _, label, amp in strain.items())
    return lines


def _order_parameter_head(spec: Any) -> str:
    sg, dd = spec.subgroup, getattr(spec, "displacive_data", None)
    child_hm = ((sg.space_group_symbol or "").strip() or str(sg.space_group_number)).replace(" ", "")
    if dd is not None and dd.subgroup_identity.context_kind == "exact_fixed_space":
        return f"exact-fixed-space coupled embedding {sg.space_group_number} {child_hm} s={sg.size} i={sg.subgroup_index}"
    pcomp = ((spec.parent_symbol or "").strip() or "P1").replace(" ", "")
    return f"{pcomp}[{_k_coords_for_mode_label(sg)}]{(sg.irrep_label or '').strip()}({_opd_direction_letter(sg)}) {sg.space_group_number} {child_hm} s={sg.size} i={sg.subgroup_index}"


def _k_coords_for_mode_label(sg: SubgroupInfo) -> str:
    coords, params = list(sg.k_coordinates or []), list(sg.k_parameters or [])
    if params and coords:
        try:
            from backend.tables.kpoints_official import format_k_point_display  # noqa: PLC0415

            if m := re.search(r"\(([^)]*)\)", format_k_point_display(int(sg.parent_sg or 0), sg.k_point_label or "", params, coords)):
                return m.group(1)
        except Exception:  # noqa: BLE001, S110
            pass
    return ",".join(str(c) for c in coords) if coords else "0,0,0"


def _opd_direction_letter(sg: SubgroupInfo) -> str:
    raw = (sg.opd_dir_raw or "").strip()
    return (re.split(r"[,;]", raw[1:-1])[0].strip() or "a") if raw.startswith("(") and raw.endswith(")") else "a"


def _parent_wyckoff_comment_lines(spec: Any) -> list[str]:
    if preset := (getattr(spec, "parent_wyckoff_lines", None) or []):
        return [str(x) for x in preset if str(x).strip()]
    if spec.parent_structure is None or not spec.parent_wyckoff_sites:
        return []
    try:
        return format_wyckoff_sites(spec.parent_structure, spec.parent_wyckoff_sites)
    except (KeyError, TypeError, ValueError, IndexError):
        return []


def _symop_loop(ops: Sequence) -> list[str]:
    xyz = [_xyz(op) for op in ops]
    if "x,y,z" in xyz:
        xyz.remove("x,y,z")
        xyz.insert(0, "x,y,z")
    return ["loop_", "_space_group_symop_id", "_space_group_symop_operation_xyz", *(f"{i} {expr}" for i, expr in enumerate(xyz, start=1))]


def _xyz(op) -> str:
    return op.as_xyz_str().replace(" ", "")


def _atom_site_loop(sites: list[dict]) -> list[str]:
    lines = [
        "loop_", "_atom_site_label", "_atom_site_type_symbol", "_atom_site_symmetry_multiplicity",
        "_atom_site_Wyckoff_symbol", "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z",
        "_atom_site_occupancy", "_atom_site_fract_symmform",
    ]
    for r in sites:
        x, y, z = (float(c) for c in r["frac"])
        lines.append(f"{r['label']:<6s} {r['element']:<4s}{r['multiplicity']:2d} {r['wyckoff']}  {_f5(x)}  {_f5(y)}  {_f5(z)}  {_f5(r['occupancy'])} {r['symmform']:<8s}")
    return lines


def _iso_mode_loops(spec: Any, sites: list[dict]) -> list[str]:
    disp, amps, labels = spec.mode_displacements_sc or {}, spec.amplitudes or {}, spec.mode_labels or {}
    lines = [f"_iso_displacivemode_number    {len(disp)}", ""]
    if disp:
        lines.extend(["loop_", "_iso_displacivemode_ID", "_iso_displacivemode_label", "_iso_displacivemode_value"])
        lines.extend(f"   {i} {labels.get(k, k)}  {_f5(float(amps.get(k, 0.0)))}" for i, k in enumerate(disp, start=1))
        lines.append("")
    data = getattr(spec, "displacive_data", None)
    if disp:
        lines.extend(_coordinate_loops(sites) if data is None else _validated_displacive_loops(data))
    lines.extend(["_iso_magneticmode_number    0", "", "", "_iso_rotationalmode_number    0", "", "", "_iso_occupancymode_number    0", ""])
    strain = getattr(spec, "strain_data", None)
    lines.extend([f"_iso_strainmode_number    {len(strain.result.modes) if strain is not None else 0}", ""])
    if strain is not None:
        lines.extend(["loop_", "_iso_strainmode_ID", "_iso_strainmode_label", "_iso_strainmode_value",
                      *(f"   {m.index} {strain.full_label(m, spec.parent_symbol)}  {_f5(a)}" for m, _, a in strain.items()), "",
                      "loop_", "_iso_strainmodenorm_ID", "_iso_strainmodenorm_value",
                      *(f"   {m.index}  {_f5(float(m.normfactor))}" for m, _, _ in strain.items()), "",
                      "loop_", "_iso_strain_ID", "_iso_strain_label", "_iso_strain_value",
                      *(f"   {r} E_{r}  {_f5(float(v))}" for r, v in enumerate(strain.cif_raw_component_values(), start=1)), "",
                      "# matrix conversion: strains(parent) = matrix * modeamplitudes",
                      "# Parent-basis engineering rows: E11 E22 E33 2E23 2E13 2E12",
                      "# Matrix and _iso_strain_value use q_raw; applied M uses q_unit=normfactor*q_raw", "",
                      "loop_", "_iso_strainmodematrix_row", "_iso_strainmodematrix_col", "_iso_strainmodematrix_value",
                      *(f"    {r}    {m.index}  {_f5(float(v))}" for m, _, _ in strain.items() for r, v in enumerate(np.asarray(m.q_raw, dtype=float), start=1) if abs(float(v)) > 5.0e-12), ""])
    return lines


def _validate_displacive_writer_frame(spec: Any, setting: _Setting, sites: list[dict], origin_shift: np.ndarray) -> None:
    data = spec.displacive_data
    model = data.model
    shift = np.asarray(origin_shift, dtype=float)
    if np.max(np.abs(shift - np.round(shift))) > 1.0e-10:
        raise ValueError("validated displacive CIF cannot apply an unrecorded writer origin shift")

    unmatched = list(setting.symmetry_ops)
    for ex in model.frame.operations:
        er, et = np.asarray(ex.rotation, dtype=float), np.asarray(ex.translation, dtype=float)
        match = next((
            op for op in unmatched
            if np.allclose(np.asarray(op.rotation_matrix, dtype=float), er, rtol=0.0, atol=1.0e-10)
            and np.allclose(np.mod(np.asarray(op.translation_vector, dtype=float) - et + 0.5, 1.0) - 0.5, 0.0, rtol=0.0, atol=1.0e-10)
        ), None)
        if match is None:
            raise ValueError("validated displacive model operations differ from the emitted CIF setting")
        unmatched.remove(match)
    if unmatched:
        raise ValueError("validated displacive model operations differ from the emitted CIF setting")

    owner = {aid: o.representative_atom_id for o in model.orbits for aid in o.member_atom_ids}
    orbit_by_rep = {o.representative_atom_id: o for o in model.orbits}
    seen: set[str] = set()
    for row in sites:
        idx = int(row["index"])
        if not (0 <= idx < len(data.atom_ids)):
            raise ValueError("CIF representative index is outside the validated atom order")
        aid = data.atom_ids[idx]
        rep = owner.get(aid)
        if rep is None:
            raise ValueError("CIF representative is absent from the validated atom mapping")
        if aid != rep:
            raise ValueError("CIF asymmetric-site representative differs from the validated model representative")
        if rep in seen:
            raise ValueError("CIF asymmetric-site labels do not match the validated atom mapping")
        row["label"] = data.representative_label(rep)
        row["symmform"] = orbit_by_rep[rep].site.symmform
        seen.add(rep)
    if seen != set(orbit_by_rep):
        raise ValueError("CIF asymmetric sites do not cover every validated child orbit")


def _validated_displacive_loops(data: Any) -> list[str]:
    model, rows = data.model, data.modes()
    mat = model.projection.matrix_array()
    free_vals = mat @ np.asarray([r.amplitude_as_angstrom * r.normfactor_per_angstrom for r in rows], dtype=float)
    axes = "xyz"
    lines = [
        "loop_", "_iso_displacivemodenorm_ID", "_iso_displacivemodenorm_value",
        *(f"   {i}  {_f5(r.normfactor_per_angstrom)}" for i, r in enumerate(rows, start=1)), "",
        "loop_", "_iso_deltacoordinate_ID", "_iso_deltacoordinate_label", "_iso_deltacoordinate_value",
        *(f"   {i} {data.representative_label(fr.representative_atom_id) + '_d' + axes[fr.axis]:<8s}  {_f5(float(v))}"
          for i, (fr, v) in enumerate(zip(model.projection.free_rows, free_vals, strict=True), start=1)), "",
        "loop_", "_iso_coordinate_label", "_iso_coordinate_formula",
    ]
    for o in model.orbits:
        label = data.representative_label(o.representative_atom_id)
        plabels = [f"{label}_{p.suffix}" for p in o.site.parameters]
        for ax, axn in enumerate("xyz"):
            formula = _coordinate_formula(_coordinate_fraction_text(o.site.representative_frac[ax]), o.site.fixed_basis[ax], plabels)
            lines.append(f'{label}_{axn:<22s} "{formula}"')
    lines.extend([
        "", "loop_", "_iso_displacivemodematrix_row", "_iso_displacivemodematrix_col", "_iso_displacivemodematrix_value",
        *(f"   {ri + 1}  {ci + 1}  {_f5(float(mat[ri, ci]))}" for ri in range(mat.shape[0]) for ci in range(mat.shape[1]) if abs(float(mat[ri, ci])) > 5.0e-12), "",
    ])
    return lines


def _fraction_text(value: Fraction) -> str:
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def _coordinate_fraction_text(value: Fraction) -> str:
    return _fraction_text(value % 1)


def _coordinate_formula(base: str, coefficients: Sequence[Fraction], parameters: Sequence[str]) -> str:
    terms = [base]
    for coeff, param in zip(coefficients, parameters, strict=True):
        if coeff != 0:
            mag = abs(coeff)
            terms.append((" + " if coeff > 0 else " - ") + (param if mag == 1 else f"{_fraction_text(mag)}*{param}"))
    return "".join(terms)


def _coordinate_loops(sites: list[dict]) -> list[str]:
    if not sites:
        return []
    free_axes, flines = [], ["loop_", "_iso_coordinate_label", "_iso_coordinate_formula"]
    for r in sites:
        parts, frac = [p.strip() for p in str(r["symmform"]).split(",")], [float(c) for c in r["frac"]]
        for i, (ax, dax) in enumerate(zip(("x", "y", "z"), ("dx", "dy", "dz"), strict=True)):
            tok, lbl = _formula_coord(frac[i]), f"{r['label']}_{ax}"
            if i < len(parts) and parts[i] != "0":
                extra = f"{r['label']}_{dax}"
                free_axes.append(extra)
                flines.append(f'{lbl:<24s} "{tok} + {extra}"')
            else:
                flines.append(f'{lbl:<24s} "{tok}"')
    lines = ["loop_", "_iso_deltacoordinate_ID", "_iso_deltacoordinate_label", "_iso_deltacoordinate_value",
             *(f"   {i} {n:<8s}  0.00000" for i, n in enumerate(free_axes, start=1)), ""] if free_axes else []
    return [*lines, *flines, ""]


def _formula_coord(value: float) -> str:
    frac = Fraction(value).limit_denominator(16)
    return format_fixed_coord(value) if abs(float(frac) - value) < 1e-4 and frac.denominator in (1, 2, 3, 4, 6, 8) else f"{value:10.5f}".rstrip()


def _parent_cell_block(spec: Any, origin_shift: np.ndarray) -> list[str]:
    lines: list[str] = []
    if spec.parent_structure is not None:
        pl = spec.parent_structure.lattice
        lines.extend([
            f"_iso_parentcell_length_a     {_f5(pl.a)}", f"_iso_parentcell_length_b     {_f5(pl.b)}", f"_iso_parentcell_length_c     {_f5(pl.c)}",
            f"_iso_parentcell_angle_alpha  {_f5(pl.alpha)}", f"_iso_parentcell_angle_beta   {_f5(pl.beta)}", f"_iso_parentcell_angle_gamma  {_f5(pl.gamma)}",
            f"_iso_parentcell_volume       {_f5(pl.volume)}",
        ])
    dd = getattr(spec, "displacive_data", None)
    sg_id = dd.subgroup_identity if dd is not None and dd.subgroup_identity.context_kind == "exact_fixed_space" else None
    if tf := _parent_to_child_transform(spec.subgroup, origin_shift, subgroup_identity=sg_id):
        lines.append(f"_iso_parent-to-child.transform_Pp_abc {tf}")
    return lines


def _parent_to_child_transform(sg: SubgroupInfo, origin_shift: np.ndarray, *, subgroup_identity: Any | None = None) -> str:
    basis = subgroup_identity.basis if subgroup_identity is not None else sg.basis_vectors
    if not basis or len(basis) != 3:
        return ""
    if subgroup_identity is not None:
        return f"{','.join(_exact_axis_to_abc(r) for r in basis)};{','.join(_fraction_text(v) for v in subgroup_identity.origin)}"
    return f"{','.join(_axis_to_abc(r) for r in basis)};{_transform_origin(sg, origin_shift)}"


def _transform_origin(sg: SubgroupInfo, origin_shift: np.ndarray) -> str:
    _ = origin_shift
    raw = (getattr(sg, "origin_raw", None) or "").strip()
    if raw.startswith("(") and raw.endswith(")"):
        return raw[1:-1]
    return raw or ",".join(_frac_or_float(float(v)) for v in np.asarray(sg.origin or [0.0, 0.0, 0.0], dtype=float))


def _format_abc_row(values: Sequence[Fraction]) -> str:
    parts: list[str] = []
    for val, axis in zip(values, "abc", strict=True):
        if val != 0:
            sign, mag = ("+" if val > 0 else "-"), abs(val)
            tok = axis if mag == 1 else f"{_fraction_text(mag)}{axis}"
            parts.append((tok if sign == "+" else f"-{tok}") if not parts else f"{sign}{tok}")
    return "".join(parts) or "0"


def _axis_to_abc(row: Sequence[float]) -> str:
    return _format_abc_row([Fraction(float(c)).limit_denominator(12) for c in row])


def _exact_axis_to_abc(row: Sequence[Fraction]) -> str:
    return _format_abc_row([Fraction(v) for v in row])


def _frac_or_float(value: float) -> str:
    frac = Fraction(value).limit_denominator(16)
    return _f5(value) if abs(float(frac) - value) > 1e-6 else _fraction_text(frac)


def _f5(value: float) -> str:
    return f"{float(value):.5f}"
