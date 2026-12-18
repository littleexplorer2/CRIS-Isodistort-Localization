"""Write ISODISTORT-style ``data.isoviz`` (!tag layout for IsoVIZ)."""
from __future__ import annotations

import math
import re
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from typing import Any

import numpy as np
from pymatgen.core import Structure
from pymatgen.core.operations import SymmOp
from pymatgen.symmetry.groups import SpaceGroup

from backend.utils.schoenflies import hm_symbol

_DEFAULT_ATOMIC_RADIUS, _DEFAULT_BOND_MIN, _DEFAULT_BOND_MAX, _DEFAULT_APPLET_WIDTH = 0.4, 0.0, 2.5, 1024
_MODE_SITE_RE = re.compile(r"\[([A-Za-z]+\d*)\s*:")

_CONV2PRIM_ROWS = {
    "I": ((-0.5, 0.5, 0.5), (0.5, -0.5, 0.5), (0.5, 0.5, -0.5)),
    "F": ((0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0)),
    "C": ((0.5, 0.5, 0.0), (-0.5, 0.5, 0.0), (0.0, 0.0, 1.0)),
    "A": ((1.0, 0.0, 0.0), (0.0, 0.5, -0.5), (0.0, 0.5, 0.5)),
    "B": ((0.5, 0.0, -0.5), (0.0, 1.0, 0.0), (0.5, 0.0, 0.5)),
}
_CENTERING_VECS = {
    "I": ((0.0, 0.0, 0.0), (0.5, 0.5, 0.5)),
    "C": ((0.0, 0.0, 0.0), (0.5, 0.5, 0.0)),
    "A": ((0.0, 0.0, 0.0), (0.0, 0.5, 0.5)),
    "B": ((0.0, 0.0, 0.0), (0.5, 0.0, 0.5)),
    "F": ((0.0, 0.0, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0)),
}


@dataclass
class _AtomLayout:
    types: list[tuple[str, str]]
    child_type_idx: list[int]
    image_source_idx: list[int]
    orbit_type_idx: dict[str, int]


def render_isodistort_isoviz(spec: Any) -> str:
    """Return official-style IsoVIZ text for ``spec``."""
    spec.assert_displacive_export_ready()
    spec.require_ordered_sites("IsoVIZ")
    from .isodistort_cif import _validated_subgroup_sites  # noqa: PLC0415

    if getattr(spec, "strain_data", None) is not None:
        from .distortion_formats import resolve_strained_export_structure  # noqa: PLC0415

        resolve_strained_export_structure(spec)

    sg, parent = spec.subgroup, spec.parent_structure
    setting, child, subgroup_sites, _ = _validated_subgroup_sites(spec, spec.structure)
    parent_sg = int(spec.parent_sg or 0)
    parent_short = (spec.parent_symbol or hm_symbol(parent_sg) or "").strip()
    child_n = int(sg.space_group_number or 1)
    child_short = (sg.space_group_symbol or hm_symbol(child_n) or str(child_n)).strip()

    lines = [
        "#isodistort_version_number ", "!isoversion 6.12", "",
        "#atom_sphere_radius_in_angstroms ", f"!atommaxradius    {_DEFAULT_ATOMIC_RADIUS:.5f}", "",
        "#angstroms_per_magneton ", "!angstromspermagneton    0.50000", "",
        "#angstroms_per_radian ", "!angstromsperradian    4.00000", "",
        "#default_isotropy_uiso_parameter ", "!defaultuiso    0.04000", "",
        "#maximum_bond_length_in_angstroms ", f"!maxbondlength    {_DEFAULT_BOND_MAX:.5f}", "",
        "#minimum_bond_length_in_angstroms ", f"!minbondlength    {_DEFAULT_BOND_MIN:.5f}", "",
        "#view_width_in_pixels ", f"!appletwidth   {_DEFAULT_APPLET_WIDTH}", "",
        "#number_of_incommensurate_modulations ", "!numberOfModulations      0", "",
        *_space_group_block("parent", parent_sg, parent_short, parent),
        *_basis_block(spec, parent_short, child_short),
        *_space_group_block("child", child_n, child_short, child),
        *_ops_block("child", child_n, child_short),
        *_ops_block("parent", parent_sg, parent_short),
    ]
    atom_lines, layout = _atom_blocks(spec, parent, child, subgroup_sites, setting.symmetry_ops)
    lines.extend(atom_lines)
    lines.extend(_mode_blocks(spec, layout))
    if spec.note:
        lines.extend([f"# note: {spec.note}", ""])
    return "\n".join(lines) + "\n"


def _space_group_block(role: str, number: int, short: str, structure: Structure | None) -> list[str]:
    lines = [
        f"#ITA number of {role} space group ", f"!{role}_space_group_number ", f"{number}", "",
        f"#ITA name of {role} space group ", f"!{role}_space_group_name_short ", f"{short:<10s}", "",
        f"#Hermann-Mauguin name of {role} space group ", f"!{role}_space_group_name ", _hm_quoted(number, short), "",
        f"#Hall symbol of {role} space group ", f"!{role}_space_group_Hall_symbol ", _hall_quoted(number), "",
    ]
    if role == "parent" and structure is not None:
        lat = structure.lattice
        vals = (lat.a, lat.b, lat.c, math.radians(lat.alpha), math.radians(lat.beta), math.radians(lat.gamma))
        lines.extend([
            "#parentcell_parameters_in_angstroms_and_radians ", "!parentcell ",
            "        " + "  ".join(f"{v:10.5f}" for v in vals), "",
        ])
    return lines


def _fmt_mat_rows(mat: np.ndarray) -> list[str]:
    return ["  " + "  ".join(f"{float(v):8.5f}" for v in row) for row in mat]


def _basis_block(spec: Any, parent_short: str, child_short: str) -> list[str]:
    sg = spec.subgroup
    origin = np.asarray(sg.origin or [0.0, 0.0, 0.0], dtype=float)
    basis = np.asarray(sg.basis_vectors or np.eye(3), dtype=float)
    try:
        parent_in_child = np.linalg.inv(basis)
    except np.linalg.LinAlgError:
        parent_in_child = np.eye(3)
    lines = [
        "#parent_origin_in_supercell_units ", "!parentorigin ",
        "   " + "  ".join(f"{float(v):8.5f}" for v in origin), "",
        "#rows_are_conventional_parent_basis_vectors_relative_to_conventional_child_basis  ", "!parentbasis ",
        *_fmt_mat_rows(parent_in_child), "",
    ]
    for tag, role, sym in (("conv2primparentbasis", "parent", parent_short), ("conv2primchildbasis", "child", child_short)):
        lines.extend([
            f"#rows_are_primitive_{role}_basis_vectors_relativeto_conventional_{role}_basis ",
            f"!{tag} ", *_fmt_mat_rows(_conv2prim_matrix(sym)), "",
        ])
    return lines


def _ops_block(role: str, number: int, short: str) -> list[str]:
    ops, centering = _ops_and_centering(number, short)
    return [
        f"#rows_are_representative_4x4_affine_conventional_{role}_space_group_operations ",
        f"!conv{role}spacegroupops", *(_affine16(op) for op in ops), "",
        f"#rows_are_conventional_{role}_space_group_centering_translations ",
        f"!conv{role}centeringvecs ", *_fmt_mat_rows(centering), "",
    ]


def _atom_blocks(
    spec: Any, parent: Structure | None, child: Structure,
    subgroup_sites: list[dict], symmetry_ops: list[SymmOp],
) -> tuple[list[str], _AtomLayout]:
    from .isodistort_cif import _in_orbit  # noqa: PLC0415

    auth = getattr(spec, "displacive_data", None)
    origin = np.asarray(getattr(spec.subgroup, "origin", None) or [0.0, 0.0, 0.0], dtype=float)
    if auth is None:
        types = _parent_type_list(spec, parent, child)
        stem_to_idx = {stem: i for i, (stem, _) in enumerate(types, start=1)}
        orbit_type_idx: dict[str, int] = {}
        child_type_idx = [
            stem_to_idx.get(_child_site_stem(site, spec, origin))
            or next((i for i, (_, e) in enumerate(types, start=1) if e == site.species_string), 1)
            for site in child
        ]
    else:
        ordered_types = auth.ordered_parent_orbit_types()
        types = [(pt.type_label, auth.parent_type_species(oid)) for oid, pt in ordered_types]
        orbit_type_idx = {oid: pt.type_index for oid, pt in ordered_types}
        if len(child) != len(auth.atom_ids):
            raise ValueError("authoritative IsoVIZ child structure and atom identity order disagree")
        by_atom = {aid: pt.type_index for _, pt in ordered_types for aid in pt.child_atom_ids}
        try:
            child_type_idx = [by_atom[aid] for aid in auth.atom_ids]
        except KeyError as exc:
            raise ValueError(f"authoritative child atom {exc.args[0]!r} has no parent-orbit type") from exc

    reps: dict[int, list[int]] = {i: [] for i in range(1, len(types) + 1)}
    for site in subgroup_sites:
        src = int(site["index"])
        reps[child_type_idx[src]].append(src)
    for src, site in enumerate(child):
        tidx = child_type_idx[src]
        if not any(_in_orbit(site.frac_coords, child[r].frac_coords, symmetry_ops) for r in reps[tidx]):
            reps[tidx].append(src)

    sub_by_src = [
        next((sn for sn, r in enumerate(reps[child_type_idx[src]], 1) if _in_orbit(site.frac_coords, child[r].frac_coords, symmetry_ops)), 1)
        for src, site in enumerate(child)
    ]
    images: list[tuple[int, int, int, np.ndarray, bool]] = []
    for tidx in range(1, len(types) + 1):
        for sub in range(1, len(reps[tidx]) + 1):
            for src, site in enumerate(child):
                if child_type_idx[src] != tidx or sub_by_src[src] != sub:
                    continue
                frac = np.mod(np.asarray(site.frac_coords, dtype=float), 1.0)
                frac[np.isclose(frac, 1.0, atol=1e-6)] = 0.0
                axes = [[0.0, 1.0] if abs(float(x)) < 1e-6 else [float(x)] for x in frac]
                for img_n, coords in enumerate(product(*axes)):
                    images.append((src, tidx, sub, np.asarray(coords), img_n == 0))

    layout = _AtomLayout(types, child_type_idx, [s for s, *_ in images], orbit_type_idx)
    lines = ["#parentatom/label/element ", "!atomtypelist "]
    lines.extend(f"   {i} {stem} {el} " for i, (stem, el) in enumerate(types, start=1))
    lines.extend(["", "#parentatom/subatom/label ", "!atomsubtypelist "])
    lines.extend(f"   {i}   {sub} {stem}_{sub} " for i, (stem, _) in enumerate(types, start=1) for sub in range(1, len(reps[i]) + 1))
    lines.extend(["", "#parentatom/type/subatom/x/y/z/_for_each_subatom ", "!atomcoordlist "])
    counters: dict[tuple[int, int], int] = {}
    for _, tidx, sub, coord, _ in images:
        counters[(tidx, sub)] = counters.get((tidx, sub), 0) + 1
        x, y, z = (float(c) for c in coord)
        lines.append(f"    {tidx:d}    {sub:d}    {counters[(tidx, sub)]}  {x:8.5f}  {y:8.5f}  {z:8.5f} ")
    lines.extend(["", "!atomsinunitcell ", *("  1" if inside else "  0" for *_, inside in images)])
    lines.extend(["", "!atomocclist ", *("  1.00000" for _ in images), ""])
    for empty in ("!atommaglist ", "!atomrotlist ", "!bondlist "):
        lines.extend([empty, ""])
    return lines, layout


def _mode_blocks(spec: Any, layout: _AtomLayout) -> list[str]:
    from .distortion_formats import _centering_multiplicity, cart_normalized_mode_matrix, compact_mode_label  # noqa: PLC0415

    sg, child = spec.subgroup, spec.structure
    primary_irrep = (sg.irrep_label or "").strip()
    n_c = _centering_multiplicity(sg.space_group_symbol or "")
    strain = getattr(spec, "strain_data", None)
    auth_rows = tuple(spec.displacive_data.modes()) if getattr(spec, "displacive_data", None) is not None else ()

    irrep_names: list[str] = [] if auth_rows else [primary_irrep or "IR"]
    for row in auth_rows:
        ir = str(row.global_irrep_label).strip()
        if not ir:
            raise ValueError("export-ready displacive mode is missing its canonical ISO irrep")
        if ir not in irrep_names:
            irrep_names.append(ir)
    if strain is not None:
        for mode in strain.result.modes:
            ir = str(mode.irrep_label or "").strip()
            if not ir:
                raise ValueError("export-ready strain mode is missing its canonical ISO irrep")
            if ir not in irrep_names:
                irrep_names.append(ir)
    if not irrep_names:
        raise ValueError("export-ready IsoVIZ data has no canonical irrep rows")
    irrep_nums = {name: i for i, name in enumerate(irrep_names, start=1)}

    lines = ["!irreplist ", *(f"  {num} {name:<10s}" for name, num in irrep_nums.items()), "",
             "#strainmodenum/amp/maxamp/irrepnum/modelabel/modevector_for_each_mode ", "!strainmodelist "]
    if strain is not None:
        for mode, label, amp in strain.items():
            lines.append(f"  {mode.index}  {amp:9.5f}  {float(strain.max_amplitude):8.5f}    {irrep_nums[str(mode.irrep_label)]} {label} ")
            lines.append("  " + "  ".join(f"{float(v):8.5f}" for v in np.asarray(mode.q_unit, dtype=float)) + " ")

    disp, labels, amps = spec.mode_displacements_sc or {}, spec.mode_labels or {}, spec.amplitudes or {}
    if not disp:
        lines.append("")
        return lines

    lines.extend(["", "#parentatom/dispmodenum/amp/maxamp/irrepnum/modelabel/(modevector_for_each_subatom)_for_each_mode ", "!displacivemodelist "])
    auth_modes = {row.key: row for row in auth_rows}
    stem_to_idx = {stem: i for i, (stem, _) in enumerate(layout.types, start=1)}
    n_child = len(layout.child_type_idx)
    for n, (key, arr) in enumerate(disp.items(), start=1):
        pretty, amp = labels.get(key, key), float(amps.get(key, 0.0))
        mat = np.asarray(arr, dtype=float)
        if mat.ndim != 2 or mat.shape[1] != 3:
            mat = np.zeros((n_child, 3), dtype=float)
        elif mat.shape[0] != n_child:
            padded = np.zeros((n_child, 3), dtype=float)
            rows = min(n_child, mat.shape[0])
            padded[:rows] = mat[:rows]
            mat = padded
        auth = auth_modes.get(key)
        if auth is None:
            parentatom = _mode_parentatom(pretty, mat, layout, stem_to_idx)
            scaled, maxamp_hint = cart_normalized_mode_matrix(mat, child.lattice.matrix, centering_mult=n_c)
        else:
            scaled, maxamp_hint, amp = auth.normalized_fractional_per_angstrom, auth.max_amplitude_angstrom, auth.amplitude_as_angstrom
            parentatom = _authoritative_mode_parentatom(auth, layout)
        type_rows = [s for s in layout.image_source_idx if layout.child_type_idx[s] == parentatom]
        if not type_rows:
            if auth is not None:
                raise ValueError(f"authoritative mode {key!r} has no IsoVIZ rows for parent-atom type {parentatom}")
            type_rows, parentatom = layout.image_source_idx, 1
        ir_num = irrep_nums[auth.global_irrep_label] if auth is not None else 1
        maxamp = float(maxamp_hint) if maxamp_hint > 1e-12 else 1.0
        short_label = compact_mode_label(_isoviz_mode_label(pretty, auth.global_irrep_label if auth is not None else (primary_irrep or "IR")))
        lines.append(f"    {parentatom}    {n}  {amp:8.5f}  {maxamp:8.5f}    {ir_num} {short_label} ")
        lines.extend(_fmt_mat_rows(scaled[type_rows]))
    lines.append("")
    return lines


def _parent_type_list(spec: Any, parent: Structure | None, child: Structure) -> list[tuple[str, str]]:
    from .isodistort_cif import _parent_site_names  # noqa: PLC0415

    types: list[tuple[str, str]] = []
    seen: set[str] = set()
    if parent is not None:
        names = _parent_site_names(spec)
        wyckoff = getattr(spec, "parent_wyckoff_sites", None) or []
        indices = (
            [int(s["representative_index"]) for s in sorted(wyckoff, key=lambda item: item["display_order"])]
            if wyckoff and all("display_order" in s for s in wyckoff)
            else range(len(parent))
        )
        for i in indices:
            site = parent[i]
            stem = names.get(i) or _stem(site.label, site.species_string)
            if stem not in seen:
                seen.add(stem)
                types.append((stem, site.species_string))
        if types:
            return types
    for site in child:
        stem = _stem(site.label, site.species_string)
        if stem not in seen:
            seen.add(stem)
            types.append((stem, site.species_string))
    return types or [("X1", "X")]


def _child_site_stem(site: Any, spec: Any, origin: np.ndarray) -> str:
    from .isodistort_cif import _site_stem  # noqa: PLC0415

    try:
        return _site_stem(site, np.asarray(site.frac_coords, dtype=float), spec, origin)
    except Exception:  # noqa: BLE001
        return _stem(getattr(site, "label", None), site.species_string)


def _mode_parentatom(pretty: str, mat: np.ndarray, layout: _AtomLayout, stem_to_idx: dict[str, int]) -> int:
    if m := _MODE_SITE_RE.search(pretty or ""):
        stem = m.group(1)
        if stem in stem_to_idx:
            return stem_to_idx[stem]
        for s, idx in stem_to_idx.items():
            if s.startswith(stem):
                return idx
    norms = np.linalg.norm(mat, axis=1)
    active = [i for i, n in enumerate(norms) if n > 1e-8]
    if not active:
        return 1
    votes: dict[int, float] = {}
    for i in active:
        t = layout.child_type_idx[i] if i < len(layout.child_type_idx) else 1
        votes[t] = votes.get(t, 0.0) + float(norms[i])
    return max(votes, key=votes.get)  # type: ignore[arg-type]


def _authoritative_mode_parentatom(mode: Any, layout: _AtomLayout) -> int:
    """Return the sole parent-atom type supported by a verified mode column."""
    key, oid, tlabel, declared = str(mode.key), str(mode.parent_orbit_id).strip(), str(mode.parent_type_label).strip(), int(mode.parent_type_index)
    if oid not in layout.orbit_type_idx:
        raise ValueError(f"authoritative mode {key!r} references parent orbit {oid!r} which is absent from the IsoVIZ type layout")
    expected = layout.orbit_type_idx[oid]
    if declared != expected:
        raise ValueError(f"authoritative mode {key!r} declares parent-atom type {declared}, but orbit {oid!r} maps to {expected}")
    if not (1 <= expected <= len(layout.types)):
        raise ValueError(f"authoritative mode {key!r} references invalid IsoVIZ parent-atom type {expected}")
    if tlabel != layout.types[expected - 1][0]:
        raise ValueError(f"authoritative mode {key!r} declares parent type label {tlabel!r}, but the IsoVIZ layout uses {layout.types[expected - 1][0]!r}")
    rows = np.asarray(mode.normalized_fractional_per_angstrom, dtype=float)
    n_exp = len(layout.child_type_idx)
    if rows.shape != (n_exp, 3) or not np.all(np.isfinite(rows)):
        raise ValueError(f"authoritative mode {key!r} has invalid shape or non-finite rows")
    norms = np.linalg.norm(rows, axis=1)
    tol = max(1.0e-12, 256.0 * np.finfo(float).eps * max(1.0, float(np.max(norms, initial=0.0))))
    active = np.flatnonzero(norms > tol)
    if active.size == 0:
        raise ValueError(f"authoritative mode {key!r} has no nonzero child-atom row")
    active_types = {layout.child_type_idx[int(i)] for i in active}
    if len(active_types) != 1:
        raise ValueError(f"authoritative mode {key!r} spans multiple IsoVIZ parent-atom types ({', '.join(map(str, sorted(active_types)))})")
    parentatom = next(iter(active_types))
    if parentatom != expected:
        raise ValueError(f"authoritative mode {key!r} has nonzero rows on parent-atom type {parentatom}, expected type {expected} for orbit {oid!r}")
    return parentatom


def _isoviz_mode_label(pretty: str, irrep: str) -> str:
    text = (pretty or "").strip()
    if not text:
        return irrep
    if m := re.match(r"^(?:[^[\s]+)?\[([^]]+)\]([A-Za-z0-9+-]+)(?:\([^)]*\))?(\[[^\]]+:[^\]]+\].*)$", text):
        k_coords, ir, rest = m.group(1), m.group(2), m.group(3)
        try:
            is_gamma = all(abs(float(Fraction(p.strip()))) <= 1e-10 for p in k_coords.split(","))
        except (ValueError, ZeroDivisionError):
            is_gamma = False
        return f"{ir}{rest}" if is_gamma else f"[{k_coords}]{ir}{rest}"
    if irrep and (m2 := re.search(rf"({re.escape(irrep)}\S*)", text)):
        return m2.group(1)
    return text


def _conv2prim_matrix(symbol: str) -> np.ndarray:
    letter = (symbol or "P").lstrip("0123456789 ").strip()[:1].upper()
    return np.array(_CONV2PRIM_ROWS[letter], dtype=float) if letter in _CONV2PRIM_ROWS else np.eye(3)


def _hm_quoted(number: int, short: str) -> str:
    from .isodistort_cif import _HM_FULL_1992, _space_hm_symbol  # noqa: PLC0415

    return f'"{_HM_FULL_1992.get(int(number)) or _space_hm_symbol(short) or short}"'


def _hall_quoted(number: int) -> str:
    try:
        from .isodistort_cif import hall_for_number  # noqa: PLC0415

        return f'"{hall_for_number(int(number))[1]}"'
    except Exception:  # noqa: BLE001
        return f'"{int(number):03d}"'


def _ops_and_centering(number: int, short: str) -> tuple[list[SymmOp], list[np.ndarray]]:
    try:
        from .isodistort_cif import _ops_from_hall, hall_for_number  # noqa: PLC0415

        if ops := _ops_from_hall(hall_for_number(int(number))[0]):
            return ops, _centering_from_symbol(short)
    except Exception:  # noqa: BLE001, S110
        pass
    try:
        pmg = SpaceGroup(short.split(maxsplit=1)[0]) if short else SpaceGroup.from_int_number(int(number))
        return list(pmg.symmetry_ops), _centering_from_symbol(short or pmg.symbol)
    except Exception:  # noqa: BLE001
        return [SymmOp.from_rotation_and_translation(np.eye(3), np.zeros(3))], [np.zeros(3)]


def _centering_from_symbol(symbol: str) -> list[np.ndarray]:
    letter = (symbol or "P")[:1].upper()
    return [np.array(v, dtype=float) for v in _CENTERING_VECS.get(letter, ((0.0, 0.0, 0.0),))]


def _affine16(op: SymmOp) -> str:
    mat = np.eye(4)
    mat[:3, :3] = np.asarray(op.rotation_matrix, dtype=float)
    mat[:3, 3] = np.mod(np.asarray(op.translation_vector, dtype=float), 1.0)
    return "  " + "  ".join(f"{float(v):8.5f}" for v in mat.reshape(-1))


def _stem(label: str | None, species: str) -> str:
    text = (label or "").strip()
    return text.split("_")[0] if text else species
