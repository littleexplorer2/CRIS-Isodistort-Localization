"""
CIF 结构读写 - 基于 pymatgen 的晶体结构输入输出

对应阶段一，步骤1：读取晶体结构文件
"""
import re
from decimal import Decimal
from itertools import combinations, product
from pathlib import Path
from sys import float_info
from typing import Any

import numpy as np
import spglib
from pymatgen.core import Composition, Structure
from pymatgen.electronic_structure.core import Magmom
from pymatgen.io.cif import CifBlock, CifParser
from pymatgen.symmetry.groups import SpaceGroup
from pymatgen.core.operations import MagSymmOp, SymmOp

from backend.tables.spacegroup_meta import hall_from_symbol
from backend.utils.config_loader import get_config
from backend.utils.lattice import determinant
from backend.utils.text_parser import parse_affine_coordinate

from . import _magnetic_setting as bns


_NUMBER = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:\(\d+\))?(?:[eE][+-]?\d+)?")


# This tolerance covers floating-point evaluation of a three-coordinate
# fractional symmetry operation on reduced coordinates, not positional error.
_COINCIDENCE = 64 * float_info.epsilon
_IT_NUMBER = "_space_group_IT_number"
_XYZ_TAGS = ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz")
_MAG_OP = "_space_group_symop_magn_operation.xyz"
_MAG_CENTER = "_space_group_symop_magn_centering.xyz"
_MOMENT = ("_atom_site_moment_label", *(f"_atom_site_moment_crystalaxis_{a}" for a in "xyz"))
_CORE_TAGS = {name.lower().replace(".", "_"): name for name in (
    _MAG_OP, _MAG_CENTER, *bns.BNS_TAGS, *_MOMENT,
    _IT_NUMBER, "_space_group_name_H-M_alt", "_space_group_name_Hall",
    "_symmetry_space_group_name_H-M", *_XYZ_TAGS, "_space_group_crystal_system", "_symmetry_cell_setting",
    "_atom_type_symbol", "_atom_type_oxidation_number", "_atom_site_label",
    "_atom_site_symmetry_multiplicity", "_atom_site_type_symbol", "_atom_site_occupancy", "_atom_site_disorder_group",
    "_atom_site_disorder_assembly", "_atom_site_attached_hydrogens",
    *(f"_cell_length_{s}" for s in "abc"),
    *(f"_cell_angle_{s}" for s in ("alpha", "beta", "gamma")),
    *(f"_atom_site_fract_{s}" for s in "xyz"),
)}
_CORE_TAGS.update({"_symmetry_int_tables_number": _IT_NUMBER,
                   "_magnetic_space_group_transform_to_standard_pp_abc": bns.BNS_SETTING,
                   "_symmetry_space_group_name_hall": "_space_group_name_Hall",
                   "_atom_site_site_symmetry_multiplicity": "_atom_site_symmetry_multiplicity",
                   "_symmetry_space_group_name_h_m": "_symmetry_space_group_name_H-M"})


def _core_block(data: dict[str, Any]) -> dict[str, Any]:
    """Normalize known core tags before any geometry or occupancy decisions."""
    result = {}
    for key, value in data.items():
        name = _CORE_TAGS.get(str(key).lower().replace(".", "_").rstrip("_"), key)
        if name == _IT_NUMBER:
            if isinstance(value, list):
                if len(value) != 1:
                    raise ValueError("ambiguous CIF space group numbers")
                value = value[0]
            token = str(value).strip()
            if token in {"?", ".", ""}:
                continue
            if not re.fullmatch(r"[+]?\d+(?:\.0+)?", token) or not 1 <= Decimal(token) <= 230:
                raise ValueError("invalid CIF space group number")
            value = str(int(Decimal(token)))
        if name in result and value != result[name]:
            raise ValueError(f"conflicting CIF {name} declarations")
        result[name] = value
    numbers = {int(result[_IT_NUMBER])} if _IT_NUMBER in result else set()
    hall = result.get("_space_group_name_Hall")
    if isinstance(hall, str) and hall not in {"?", "."}:
        numbers.add(hall_from_symbol(hall)[1])
    for name in ("_space_group_name_H-M_alt", "_symmetry_space_group_name_H-M"):
        symbol = result.get(name)
        if not isinstance(symbol, str) or symbol in {"?", "."}:
            continue
        try:
            declared = SpaceGroup(symbol)
        except ValueError:
            continue  # additional settings require the operation check below
        numbers.add(declared.int_number)
    if len(numbers) > 1:
        raise ValueError("conflicting CIF space group name and number")
    if numbers:
        result[_IT_NUMBER] = str(numbers.pop())
    return result


def _affine_xyz(raw: str):
    parts = str(raw).lower().split(",")
    try:
        rows = [parse_affine_coordinate(part, "xyz") for part in parts]
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError(f"invalid CIF symmetry operation {raw!r}") from exc
    if len(rows) != 3 or any(row is None for row in rows):
        raise ValueError(f"invalid CIF symmetry operation {raw!r}")
    rotation = tuple(row[0] for row in rows)
    # Keep integer entries in the consecutive-integer range of binary64.
    if (any(x.denominator != 1 or abs(x) >= 2**53 for r in rotation for x in r)
            or abs(determinant(rotation)) != 1):
        raise ValueError(f"invalid CIF rotation in symmetry operation {raw!r}")
    shift = tuple(row[1] % 1 for row in rows)
    return rotation, shift


def _explicit_operations(data: dict[str, Any]) -> list[SymmOp] | None:
    """Read whole affine expressions before converting to pymatgen floats.

    A second spelling of the operation loop must describe the same action
    modulo whole-cell translations. Compare exact rational sets, not row
    order or string spellings. See the main manuscript, sec:inputguard.
    """
    chosen = None
    for tag in _XYZ_TAGS:
        if tag not in data:
            continue
        values = data[tag]
        operations = {}
        for raw in (values if isinstance(values, list) else [values]):
            rotation, shift = _affine_xyz(raw)
            operations[rotation, shift] = None
        if not operations:
            raise ValueError("empty CIF symmetry operation list")
        if chosen is None:
            chosen = operations
        elif chosen.keys() != operations.keys():
            raise ValueError("conflicting CIF symmetry operation lists")
    if chosen is None:
        return None
    return [SymmOp.from_rotation_and_translation(np.array(rot, float), np.array(t, float))
            for rot, t in chosen]


def _magnetic_operations(raw: str | list[str], *, centering: bool = False):
    """Read (R,t,theta) without inferring a missing time-reversal sign."""
    for item in raw if isinstance(raw, list) else [raw]:
        xyz, _, sign = item.rpartition(",")
        if xyz.count(",") != 2 or sign.strip() not in {"1", "+1", "-1"}:
            raise ValueError(f"invalid magCIF operation {item!r}")
        rotation, shift = _affine_xyz(xyz)
        if centering and not np.array_equal(rotation, np.eye(3)):
            raise ValueError("magCIF centering must be a signed translation")
        yield rotation, shift, int(sign)


class _StructureParser(CifParser):
    def get_magsymops(self, data: CifBlock) -> list[MagSymmOp]:
        # Expansion keeps the first image of a site. Sites related by a
        # unitary translation admit identical sets of (R,theta), so keep
        # each such set of operators contiguous. This applies the same
        # floating-point transform to equivalent moments, independent of
        # row order. Every stabilizer image is still checked separately.
        return sorted(self._signed_operations(data.data), key=lambda op: (
            op.time_reversal != 1, not np.array_equal(op.rotation_matrix, np.eye(3)),
            tuple(op.rotation_matrix.flat), tuple(op.translation_vector),
        ))

    @staticmethod
    def _signed_operations(block: dict[str, Any]) -> list[MagSymmOp]:
        group = bns.declared_group(block)
        setting = block.get(bns.BNS_SETTING)
        if setting in ("?", ".", ""):
            setting = None
        actions = {}
        if _MAG_OP in block:
            centers = list(_magnetic_operations(block.get(_MAG_CENTER, "x,y,z,+1"), centering=True))
            for rotation, t, sign in _magnetic_operations(block[_MAG_OP]):
                for _, u, parity in centers:
                    total = tuple((a + b) % 1 for a, b in zip(t, u, strict=True))
                    actions[rotation, total, sign * parity] = None
            if not actions:
                raise ValueError("empty magCIF operation list")
            if group is not None and setting and actions.keys() != bns.in_current_cell(group, setting, len(actions)):
                raise ValueError("magCIF operations contradict the declared BNS setting")
        elif _MAG_CENTER in block:
            raise ValueError("magCIF centering requires the operation list")
        elif group is not None:
            if not setting:
                return group.symmetry_ops
            actions = dict.fromkeys(sorted(bns.in_current_cell(group, setting, None)))
        else:
            # A full-cell P1 listing (e.g. CifWriter) needs no further expansion.
            ordinary = _explicit_operations(block)
            if (block.get(_IT_NUMBER) not in (None, "1") or
                    (ordinary is not None and (len(ordinary) != 1 or
                     not np.array_equal(ordinary[0].affine_matrix, np.eye(4))))):
                raise ValueError("nontrivial magCIF symmetry requires signed operations or BNS")
            return [MagSymmOp.from_rotation_and_translation_and_time_reversal()]
        return [
            MagSymmOp.from_rotation_and_translation_and_time_reversal(
                np.asarray(rotation, float), np.asarray(shift, float), sign,
            )
            for rotation, shift, sign in actions
        ]

    def _parse_magmoms(self, data: CifBlock) -> dict[str, np.ndarray]:
        """An explicitly supplied vector must survive as a vector, never a default zero."""
        self.source_moments: dict[str, np.ndarray] = {}
        if not any(k.lower().startswith("_atom_site_moment") for k in data.data):
            return {}
        columns = []
        for key in _MOMENT:
            if key not in data.data:
                raise ValueError(f"magCIF requires {key}")
            values = data[key]
            columns.append(values if isinstance(values, list) else [values])
        if not columns[0] or len({len(col) for col in columns}) != 1:
            raise ValueError("inconsistent magCIF moment row counts")
        labels = data.data.get("_atom_site_label", [])
        sites = set(labels)
        if len(sites) != len(labels):
            raise ValueError("ambiguous magCIF atom labels")
        moments = self.source_moments
        for label, *components in zip(*columns, strict=True):
            if label not in sites or label in {"?", ".", ""} or label in moments:
                raise ValueError(f"invalid or duplicate magCIF moment label {label!r}")
            vector = []
            for component in components:
                token = str(component).strip()
                if not _NUMBER.fullmatch(token):
                    raise ValueError(f"unknown magCIF magnetic moment for {label}")
                number = Decimal(re.sub(r"\(\d+\)", "", token))
                value = float(number)
                if not np.isfinite(value) or (value == 0 and number != 0):
                    raise ValueError(f"unrepresentable magCIF magnetic moment for {label}")
                vector.append(value)
            moments[label] = np.array(vector)
        return moments

    def _sanitize_data(self, data: CifBlock) -> CifBlock:
        # Defer core validation until block selection. A subsequent unused
        # data block must not invalidate a valid first structure.
        return data

    def prepare(self, block: CifBlock) -> None:
        block.data = _core_block(block.data)
        # Pymatgen detects magnetic fields across the entire file. Only tags
        # from the selected structural block may change its interpretation.
        names = [k.lower().replace(".", "_") for k in block.data]
        magnetic = any(k.startswith(("_space_group_magn", "_atom_site_moment",
                                     "_space_group_symop_magn")) for k in names)
        self.feature_flags["magcif"] = magnetic
        dimension = next((value for k, value in block.data.items()
                          if k.lower().replace(".", "_") == "_cell_modulation_dimension"), "0")
        if str(dimension).strip() not in {"0", ".", "?"} or any(
            k.startswith(("_cell_wave_vector", "_space_group_ssg", "_space_group_symop_ssg"))
            or (k.startswith("_atom_site") and any(s in k for s in ("_fourier", "_crenel", "_sawtooth")))
            for k in names
        ):
            raise ValueError("Modulated CIF requires explicit modulation support in the structure reader")
        self.feature_flags["magcif_incommensurate"] = False
        _check_site_weights(block.data)
        super()._sanitize_data(block)

    def get_symops(self, data: CifBlock) -> list[SymmOp]:
        hall = data.data.get("_space_group_name_Hall")
        explicit = _explicit_operations(data.data)
        if explicit is not None:
            return explicit
        if isinstance(hall, str) and hall not in {"?", "."}:
            db = spglib.get_symmetry_from_database(hall_from_symbol(hall)[0])
            return [SymmOp.from_rotation_and_translation(rot, t)
                    for rot, t in zip(db["rotations"], db["translations"], strict=True)]
        return super().get_symops(data)


def _check_site_weights(data: dict[str, Any]) -> None:
    """Preserve measured occupancies, never infer missing joint probabilities.

    The static site model accepts marginal weights only. A CIF refinement may
    report other estimates, but substituting full occupancy, deleting a row or
    collapsing explicit assembly membership changes the physical input.
    """
    if "_atom_site_fract_x" not in data:
        return
    for axis in "xyz":
        key = "_atom_site_fract_" + axis
        values = data.get(key, [])
        if not isinstance(values, list) or not values:
            raise ValueError("missing fractional coordinate column")
        for i, raw in enumerate(values):
            token = str(raw).strip()
            if not _NUMBER.fullmatch(token):
                raise ValueError(f"unknown CIF fractional coordinate {key} row {i+1}")
            # Reduce whole-cell translations before applying the symmetry
            # operations. Keep the exponent following any uncertainty.
            exact = Decimal(re.sub(r"\(\d+\)", "", token))
            values[i] = str(exact % 1)
    occupancy = "_atom_site_occupancy"
    for key in ("_atom_site_disorder_group", "_atom_site_disorder_assembly"):
        if key in data:
            values = data[key] if isinstance(data[key], list) else [data[key]]
            if any(str(v).strip() not in {"", ".", "?", "0"} for v in values):
                raise ValueError("Correlated CIF disorder requires explicit joint site modelling")
    if occupancy not in data:
        return  # Core CIF default for an absent column is 1.
    raw = data[occupancy]
    values = raw if isinstance(raw, list) else [raw]
    if len(values) != len(data["_atom_site_fract_x"]):
        raise ValueError("CIF occupancy and coordinate row counts differ")
    normalized = []
    for row, value in enumerate(values, 1):
        token = str(value).strip()
        # Strip the standard uncertainty only, not a following exponent.
        if not _NUMBER.fullmatch(token):
            raise ValueError(f"CIF occupancy row {row} needs a known numeric value")
        number = Decimal(re.sub(r"\(\d+\)", "", token))
        if number > 0 and number <= Decimal(str(Composition.amount_tolerance)):
            raise ValueError(f"CIF occupancy row {row} is below reliable composition resolution")
        if not 0 <= number <= 1:
            raise ValueError(f"CIF occupancy row {row} outside supported interval [0,1]")
        normalized.append(str(number))
    data[occupancy] = normalized


def _check_operations(data: dict[str, Any], ops: list[SymmOp], lattice: np.ndarray) -> None:
    """Check a Seitz operation list including any time-reversal character, without refitting the coordinates."""
    rotations = np.array([op.rotation_matrix for op in ops])
    shifts = np.array([op.translation_vector for op in ops]) % 1
    if (not len(ops) or not np.isfinite(rotations).all() or not np.isfinite(shifts).all()
            or not np.array_equal(rotations, np.rint(rotations))
            or not np.all(np.rint(np.abs(np.linalg.det(rotations))) == 1)):
        raise ValueError("missing or nonintegral CIF space group rotations")
    # A maps fractional columns to Cartesian positions. Removing the nearest
    # orthogonal factor of A R A^-1 leaves a length error per basis vector.
    axes = lattice.T
    cart = axes @ rotations @ np.linalg.inv(axes)
    u, _, vt = np.linalg.svd(cart)
    discrepancy = (cart - u @ vt) @ axes
    cfg = get_config()
    if np.max(np.linalg.norm(discrepancy, axis=1)) > cfg.symmetry_cartesian_tolerance_angstrom:
        raise ValueError("CIF space group does not preserve the declared lattice metric")

    rotations = rotations.astype(int)
    magnetic = isinstance(ops[0], MagSymmOp)
    explicit = magnetic or any(k in data for k in _XYZ_TAGS)
    if explicit:
        # Test every product modulo integer translation. A finite nonempty
        # closed subset of invertible affine operations is already a group.
        signs = np.array([op.time_reversal if magnetic else 1 for op in ops])
        buckets: dict[tuple[bytes, int], list[np.ndarray]] = {}
        for rot, shift, sign in zip(rotations, shifts, signs, strict=True):
            buckets.setdefault((rot.tobytes(), sign), []).append(shift)
        by_rotation = {key: np.asarray(rows) for key, rows in buckets.items()}

        def contains(rot, shift, sign=1):
            expected = by_rotation.get((np.asarray(rot, dtype=int).tobytes(), sign))
            if expected is None:
                return False
            delta = expected - shift
            return bool(np.any(np.all(np.abs(delta - np.rint(delta)) <= _COINCIDENCE, axis=1)))

        for rot, shift, sign in zip(rotations, shifts, signs, strict=True):
            products = zip(rot @ rotations, shifts @ rot.T + shift, sign * signs, strict=True)
            if any(not contains(r, t, theta) for r, t, theta in products):
                raise ValueError("CIF space group operations are not closed modulo lattice translations")
        if magnetic:
            if _MAG_OP in data:
                bns.check_type(data, ops, lattice, cfg.affine_exact_cartesian_tolerance_angstrom)
            return  # The nuclear parent need not have the magnetic cell or symmetry.
        hall = data.get("_space_group_name_Hall")
        if isinstance(hall, str) and hall not in {"?", "."}:
            db = spglib.get_symmetry_from_database(hall_from_symbol(hall)[0])
            if len(ops) != len(db["rotations"]) or any(
                not contains(r, t) for r, t in zip(db["rotations"], db["translations"], strict=True)
            ):
                raise ValueError("CIF operations contradict the explicit Hall setting or origin")

    if _IT_NUMBER in data:
        # Type alone, unlike an explicit Hall setting, allows an origin shift.
        actual = spglib.get_spacegroup_type_from_symmetry(
            rotations, shifts, lattice=lattice, symprec=cfg.affine_exact_cartesian_tolerance_angstrom,
        )
        if actual is None or int(actual.number) != int(data[_IT_NUMBER]):
            raise ValueError("CIF space group and expanded operations disagree")


def _check_magnetic_images(data: dict[str, Any], structure: Structure, parser: _StructureParser) -> None:
    """Verify all source images, including operations fixing the same site (sec:inputguard)."""
    axes = structure.lattice.matrix.T.copy()
    # Lattice.from_parameters puts c along z and a in xz. Evaluate exact
    # right angles as such, so cos(pi/2) roundoff does not mask a weak axis.
    alpha, beta, gamma = structure.lattice.angles
    if alpha == 90:
        axes[2, 1] = 0
    if beta == 90:
        axes[2, 0] = 0
    if gamma == 90 and (alpha == 90 or beta == 90):
        axes[0, 1] = 0
    lengths = np.linalg.norm(axes, axis=0)
    # In crystal-axis components m, m_cart = A diag(1/lengths) m.
    # Acting in fractional coordinates avoids an inverse of an oblique basis.
    signed = np.asarray([op.time_reversal * round(np.linalg.det(op.rotation_matrix)) * op.rotation_matrix
                         for op in parser.symmetry_operations])
    labels = data.get("_atom_site_label", [])
    rows = {label: i for i, label in enumerate(labels)}
    for label, vector in parser.source_moments.items():
        i = rows[label]
        position = np.array([float(data["_atom_site_fract_" + a][i]) for a in "xyz"])
        sites = [site for site in structure if site.label == label]
        if not sites:
            raise ValueError(f"lost magCIF magnetic site {label}")
        coords = np.array([s.frac_coords for s in sites])
        actual = np.array([s.properties["magmom"].global_moment for s in sites])
        expected = (signed @ (vector / lengths)) @ axes.T
        # Roundoff scale before cancellations in the 3-component products.
        scale = (np.abs(signed) @ (np.abs(vector) / lengths)) @ np.abs(axes.T)
        if not all(np.isfinite(x).all() for x in (actual, expected, scale)):
            raise ValueError(f"nonfinite magCIF magnetic moment for {label}")
        for op, value, bound in zip(parser.symmetry_operations, expected, scale, strict=True):
            delta = coords - op.operate(position)
            hits = np.flatnonzero(np.all(np.abs(delta - np.rint(delta)) <= _COINCIDENCE, axis=1))
            if len(hits) != 1 or np.any(np.abs(actual[hits[0]] - value) > _COINCIDENCE * bound):
                raise ValueError(f"magCIF moment lost or incompatible with symmetry at {label}")


def _fixed_in_box(matrix: np.ndarray, residual: np.ndarray, widths: np.ndarray) -> bool:
    """One common correction must satisfy all three fixed-point equations.

    A nonempty intersection of a closed bounded box and an affine space has
    a vertex. Three independent active constraints determine that vertex.
    """
    constraints = np.vstack((matrix, np.eye(3)))
    for rows in combinations(range(6), 3):
        active = constraints[list(rows)]
        # R-I and the coordinate normals have integer entries.
        if round(np.linalg.det(active)) == 0:
            continue
        rhs = [(-residual[i],) if i < 3 else (-widths[i-3], widths[i-3]) for i in rows]
        for corner in product(*rhs):
            change = np.linalg.solve(active, corner)
            if (np.all(np.abs(change) <= widths + _COINCIDENCE)
                    and np.all(np.abs(matrix @ change + residual) <= _COINCIDENCE)):
                return True
    return False


def _check_orbit_precision(fields: list[str], ops: list[MagSymmOp], axes: np.ndarray, row: int) -> None:
    """Diagnose, never snap, possible fixed points at the stated decimal resolution."""
    position = np.array([float(x) for x in fields])
    powers = [Decimal(x).as_tuple().exponent for x in fields]
    widths = np.array([.5 * 10.**p if p < 0 else 0. for p in powers])
    diff = np.array([op.rotation_matrix for op in ops]) - np.eye(3)
    delta = diff @ position + np.array([op.translation_vector for op in ops])
    delta -= np.rint(delta)
    unresolved = (np.any(np.abs(delta) > _COINCIDENCE, axis=1)
                  & np.all(np.abs(delta) <= np.abs(diff) @ widths + _COINCIDENCE, axis=1))
    for idx in np.flatnonzero(unresolved):
        if (np.linalg.norm(delta[idx] @ axes) <= get_config().symmetry_cartesian_tolerance_angstrom
                and _fixed_in_box(diff[idx], delta[idx], widths)):
            raise ValueError(f"ambiguous magCIF multiplicity in row {row}; supply more digits or the orbit size")


def _check_expansion(parser: CifParser, data: dict[str, Any], structure: Structure) -> None:
    """Check supplied operations in their own setting and declared orbit sizes."""
    ops = parser.symmetry_operations
    _check_operations(data, ops, structure.lattice.matrix)
    if parser.feature_flags["magcif"]:
        _check_magnetic_images(data, structure, parser)
    mult = data.get("_atom_site_symmetry_multiplicity")
    if mult is None:
        if not parser.feature_flags["magcif"]:
            return
        mult = ["?"] * len(data["_atom_site_fract_x"])
    if not isinstance(mult, list):
        mult = [mult]
    if len(mult) != len(data["_atom_site_fract_x"]):
        raise ValueError("CIF multiplicity and coordinate row counts differ")
    for i, count in enumerate(mult):
        fields = [data["_atom_site_fract_" + a][i] for a in "xyz"]
        if count in {"?", "."}:
            if parser.feature_flags["magcif"]:
                _check_orbit_precision(fields, ops, structure.lattice.matrix, i+1)
            continue
        position = [float(x) for x in fields]
        orbit = []
        for op in ops:
            image = op.operate(position)
            if orbit:
                delta = np.asarray(orbit) - image
                if np.any(np.all(np.abs(delta - np.rint(delta)) <= _COINCIDENCE, axis=1)):
                    continue
            orbit.append(image)
        if not str(count).isdigit() or len(orbit) != int(count):
            raise ValueError(f"CIF orbit multiplicity disagrees in row {i+1}; check site precision")


def _verify_explicit_weights(parser: CifParser, data: dict[str, Any], structure: Structure) -> None:
    """Reject any loss from approximate grouping of distinct compositions."""
    if "_atom_site_occupancy" not in data:
        return
    sites = structure.frac_coords
    names = data.get("_atom_site_type_symbol", data["_atom_site_label"])
    totals: dict[tuple[int, str], list[float]] = {}
    for i, raw in enumerate(data["_atom_site_occupancy"]):
        if not (weight := float(raw)):
            continue
        symbol = parser._parse_symbol(names[i])
        position = [float(data["_atom_site_fract_" + a][i]) for a in "xyz"]
        delta = sites - position
        hits = np.flatnonzero(np.all(np.abs(delta - np.rint(delta)) <= _COINCIDENCE, axis=1))
        if len(hits) != 1 or not symbol:
            raise ValueError(f"ambiguous CIF occupancy assignment in row {i+1}")
        totals.setdefault((int(hits[0]), symbol), []).append(weight)
    for (site, symbol), values in totals.items():
        actual = structure[site].species.element_composition[symbol]
        expected = sum(values)
        if abs(actual - expected) > len(values) * float_info.epsilon * max(actual, expected):
            raise ValueError("CIF occupancy changed during site or species grouping")


def _magnetic_primitive(structure: Structure) -> Structure:
    # The primitive finder groups properties by str(value). Magmom.__str__
    # keeps only a signed norm; exact float tuples keep all three components.
    vectors = [tuple(map(float, s.properties["magmom"].global_moment)) for s in structure]
    structure.add_site_property("magmom", vectors)
    result = structure.get_primitive_structure(
        tolerance=_COINCIDENCE * min(structure.lattice.abc), use_site_props=True,
    )
    result.add_site_property("magmom", [Magmom(s.properties["magmom"]) for s in result])
    return result


def _first_parsed_structure_block(
    file_path: str | Path, *, primitive: bool = False,
) -> tuple[Structure, dict[str, Any]] | None:
    """Pair the actual structure and its metadata even after a FullProf preamble."""
    # Snapping 0.33336 to 1/3 is not a unit-independent position tolerance.
    parser = _StructureParser(str(file_path), frac_tolerance=0, site_tolerance=_COINCIDENCE)
    # Pymatgen has no public structure -> source block mapping.
    for block in parser._cif.data.values():
        if not any(str(k).lower().replace(".", "_") == "_atom_site_fract_x" for k in block.data):
            continue
        parser.prepare(block)
        structure = parser._get_structure(
            block, primitive=False, symmetrized=False, check_occu=True,
        )
        if structure is None:
            raise ValueError("CIF structure has no supported occupied sites")
        _check_expansion(parser, block.data, structure)
        _verify_explicit_weights(parser, block.data, structure)
        if primitive:
            if parser.feature_flags["magcif"]:
                structure = _magnetic_primitive(structure)
            else:
                structure = structure.get_primitive_structure().get_reduced_structure()
        return structure, dict(block.data)
    return None


def read_cif(file_path: str | Path, primitive: bool = False) -> Structure:
    """
    读取 CIF 文件，返回 pymatgen Structure 对象

    Args:
        file_path: CIF 文件路径
        primitive: 是否转为原胞

    Returns:
        Structure: pymatgen 晶体结构对象
    """
    parsed = _first_parsed_structure_block(file_path, primitive=primitive)
    if parsed is None:
        raise ValueError("CIF has no readable structure")
    return parsed[0]


def read_cif_space_group_number(file_path: str | Path) -> int | None:
    """Read the selected block's declared number or resolved symbol.

    Do not infer a group from the decoration. Method 4 normalizes in the
    selected mode frame, including when the observed sites are given in P1.
    """
    parsed = _first_parsed_structure_block(file_path)
    if parsed is None:
        return None
    value = parsed[1].get(_IT_NUMBER)
    return int(value) if value is not None else None


def read_structure(file_path: str | Path) -> Structure:
    """按扩展名读取常见晶体结构文件（CIF / VASP POSCAR / xyz）。

    格式兼容层（对应“格式兼容用例”）：科研用户常用的结构文件格式均可作为
    母相输入。pymatgen 的 ``Structure.from_file`` 自动识别扩展名，未知
    格式抛 ``ValueError``（明确报错，不静默）。

    Args:
        file_path: 结构文件路径（.cif / .vasp / POSCAR / CONTCAR / .xyz）

    Returns:
        Structure: pymatgen 晶体结构对象
    """
    path = Path(file_path)
    if path.suffix.lower() == ".cif":
        return read_cif(path)
    if path.suffix.lower() in (".vasp", ".xyz") or path.name.upper() in (
        "POSCAR", "CONTCAR",
    ):
        return Structure.from_file(str(path))
    raise ValueError(
        f"不支持的结构文件格式: {path.name}（支持 CIF / VASP POSCAR / xyz）"
    )
