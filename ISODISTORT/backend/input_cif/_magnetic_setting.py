"""BNS identifiers and signed Seitz operations in the input cell (sec:inputguard)."""
from typing import Any

import numpy as np
import spglib
from pymatgen.core.operations import MagSymmOp
from pymatgen.symmetry.maggroups import MagneticSpaceGroup

from backend.utils.affine_embeddings import translation_cosets
from backend.utils.lattice import (
    add_vec, crystallographic_fraction, determinant, identity_matrix, inverse,
    is_integral, mat_vec, multiply, rational_matrix, rational_vector, sub_vec,
    translation_lattice_from_cosets, transpose,
)
from backend.utils.text_parser import parse_affine_coordinate

BNS_NAME = "_space_group_magn.name_BNS"
BNS_NUMBER = "_space_group_magn.number_BNS"
BNS_SETTING = "_space_group_magn.transform_BNS_Pp_abc"
BNS_MATRIX = "_space_group_magn.transform_BNS_Pp"
BNS_TAGS = (BNS_NAME, BNS_NUMBER, BNS_SETTING, BNS_MATRIX)


def _label(number: str) -> str:
    parts = number.split(".")
    if len(parts) != 2 or not all(s.isascii() and s.isdigit() for s in parts):
        raise ValueError("invalid magCIF BNS number")
    return MagneticSpaceGroup([int(s) for s in parts]).sg_symbol


def declared_group(data: dict[str, Any]) -> MagneticSpaceGroup | None:
    """Validate both pieces of identification, even with an explicit loop."""
    def value(key):
        raw = data.get(key)
        if raw in (None, "", "?", "."):
            return ""
        if not isinstance(raw, str):
            raise ValueError(f"invalid magCIF BNS field {key}")
        return raw.strip()

    number, name = value(BNS_NUMBER), value(BNS_NAME)
    if value(BNS_MATRIX):
        raise ValueError("magCIF BNS matrix form unsupported; use transform_BNS_Pp_abc")
    if not (number or name):
        if value(BNS_SETTING):
            raise ValueError("magCIF BNS setting needs a name or number")
        return None
    try:
        group = MagneticSpaceGroup(_label(number) if number else name)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("unknown magCIF BNS number or name") from exc
    if name and group.sg_symbol != "".join(name.split()):
        raise ValueError("conflicting magCIF BNS number and name")
    return group


def _setting(raw: str):
    # The columns give the standard basis in the current frame, not its inverse.
    try:
        basis, origin = raw.lower().split(";")
        cols = [parse_affine_coordinate(s, "abc") for s in basis.split(",")]
        if any(row is None or row[1] for row in cols):
            raise ValueError
        return transpose(rational_matrix([row[0] for row in cols])), rational_vector(origin.split(","))
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("invalid magCIF BNS basis or origin") from exc


def in_current_cell(group: MagneticSpaceGroup, setting: str, explicit_count: int | None):
    """Conjugate by x_cur = P x_BNS + p and enumerate the *unitary* translation lattice."""
    basis, origin = _setting(setting)
    back = inverse(basis)
    standard = group.symmetry_ops
    size = len(standard) / abs(determinant(basis))
    if size.denominator != 1 or (explicit_count is not None and size != explicit_count):
        raise ValueError("magCIF BNS cell index disagrees with signed operations")
    if explicit_count is None and not is_integral(basis):
        raise ValueError("a fractional magCIF BNS basis requires an explicit magnetic operation list")
    transformed = set()
    unitary = []
    for op in standard:
        rotation = rational_matrix(op.rotation_matrix)
        shift = tuple(crystallographic_fraction(v) for v in op.translation_vector)
        if rotation == identity_matrix() and op.time_reversal == 1:
            unitary.append(shift)
        rot = multiply(multiply(basis, rotation), back)
        if not is_integral(rot):
            raise ValueError("nonintegral magCIF BNS rotation in the declared cell")
        t = add_vec(mat_vec(basis, shift), sub_vec(origin, mat_vec(rot, origin)))
        transformed.add((rot, tuple(v % 1 for v in t), op.time_reversal))
    # Lattice helpers take row bases. An anti-translation cannot identify two cells.
    lattice = multiply(translation_lattice_from_cosets(unitary), transpose(basis))
    if not is_integral(inverse(lattice)):
        raise ValueError("magCIF BNS setting does not preserve the current cell translations")
    cosets = translation_cosets(lattice, identity_matrix())
    actions = {(r, tuple(v % 1 for v in add_vec(t, u)), s) for r, t, s in transformed for u in cosets}
    if len(actions) != size:
        raise ValueError("inconsistent magCIF BNS orbit of signed operations")
    return actions


def check_type(data, operations: list[MagSymmOp], lattice: np.ndarray, tolerance: float) -> None:
    """Without a declared setting, test the type without imposing a particular origin."""
    if data.get(BNS_SETTING) not in (None, "", "?", "."):
        return
    group = declared_group(data)
    if group is None:
        return
    actual = spglib.get_magnetic_spacegroup_type_from_symmetry(
        [op.rotation_matrix for op in operations], [op.translation_vector for op in operations],
        [int(op.time_reversal == -1) for op in operations], lattice=lattice, symprec=tolerance,
    )
    if actual is None or _label(actual.bns_number) != group.sg_symbol:
        raise ValueError("magCIF operations disagree with the BNS group type")
