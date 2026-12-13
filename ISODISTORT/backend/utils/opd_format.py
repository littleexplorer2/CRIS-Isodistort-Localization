"""Format Method 1 order-parameter lines to match the official ISODISTORT OPD page."""
from __future__ import annotations

import math
import re
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from numbers import Integral, Real

from pymatgen.symmetry.groups import SpaceGroup

from .lattice import inverse, rational_matrix, transpose

_IRREP_WIDTH = 9
_OPD_WIDTH = 5
_DIR_NUM = r"(?:\d+(?:\.\d+)?|\.\d+)(?:/\d+)?"
_DIR_TERM_RE = re.compile(
    rf"(?P<sign>[+-]?)(?:(?P<coefficient>{_DIR_NUM})?\*?(?P<variable>[A-Za-z])(?:/(?P<divisor>\d+))?|(?P<constant>{_DIR_NUM}))"
)


def direction_coefficient_matrix(value: str) -> tuple[tuple[Fraction, ...], ...]:
    """Parse an exact homogeneous OPD/VECTOR selector."""
    compact = re.sub(r"\s+", "", str(value))
    if compact.upper().startswith("VECTOR,"):
        compact = f"({compact[len('VECTOR,'):]})"
    if not (compact.startswith("(") and compact.endswith(")")):
        raise ValueError("direction vector must be parenthesized or use VECTOR")
    components = re.split(r"[;,]", compact[1:-1])
    if not components or any(c == "" for c in components):
        raise ValueError("direction vector has an empty component")
    parsed: list[dict[str, Fraction]] = []
    variables: set[str] = set()
    spellings: dict[str, set[str]] = {}
    for expr in components:
        if expr == "0":
            parsed.append({})
            continue
        coeffs: dict[str, Fraction] = {}
        offset = 0
        while offset < len(expr):
            m = _DIR_TERM_RE.match(expr, offset)
            if m is None or m.end() == offset:
                raise ValueError(f"unsupported symbolic direction component {expr!r}")
            sign_text = m.group("sign")
            body = expr[offset + len(sign_text):m.end()]
            if (offset > 0 and not sign_text) or (body.startswith("*") and m.group("coefficient") is None):
                raise ValueError(f"unsupported symbolic direction component {expr!r}")
            sign = -1 if sign_text == "-" else 1
            var = m.group("variable")
            if var is None:
                if Fraction(m.group("constant")) != 0:
                    raise ValueError("direction vector must be homogeneous")
            else:
                spellings.setdefault(var.casefold(), set()).add(var)
                coeff = Fraction(m.group("coefficient") or 1)
                if m.group("divisor"):
                    coeff /= int(m.group("divisor"))
                coeffs[var] = coeffs.get(var, Fraction(0)) + sign * coeff
                variables.add(var)
            offset = m.end()
        parsed.append({k: v for k, v in coeffs.items() if v})
    if any(len(names) > 1 for names in spellings.values()):
        raise ValueError("direction vector mixes case-distinct parameter names")
    if not variables:
        raise ValueError("direction vector has no free parameter")
    ordered = sorted(variables)
    return tuple(tuple(row.get(n, Fraction(0)) for n in ordered) for row in parsed)


def format_number(value: float | int | str | Fraction) -> str:
    """Render a coordinate without inventing a nearby rational value."""
    if isinstance(value, str):
        return value.strip() or "0"
    if isinstance(value, Fraction):
        frac = value
    elif isinstance(value, Integral):
        return str(int(value))
    elif isinstance(value, Real):
        num = float(value)
        if not math.isfinite(num):
            raise ValueError(f"Coordinate must be finite, got {value!r}")
        if num == 0:
            return "0"
        frac = Fraction.from_float(num)
        if frac.denominator > 65_536:
            return repr(num)
    else:
        raise TypeError(f"Unsupported coordinate value: {value!r}")
    return str(frac.numerator) if frac.denominator == 1 else f"{frac.numerator}/{frac.denominator}"


def format_tuple(values: Sequence[float | int | str | Fraction], raw: str | None = None) -> str:
    if raw:
        text = raw.strip()
        if text:
            return text if (text.startswith("(") and text.endswith(")")) else f"({text})"
    return "(" + ",".join(format_number(v) for v in values) + ")"


def format_basis(vectors: Sequence[Sequence[float | int | str | Fraction]], raw: str | None = None) -> str:
    return raw.strip() if raw else ",".join(format_tuple(row) for row in vectors)


def _opd_arm_nonzero(arm: str) -> bool:
    for part in arm.split(","):
        tok = part.strip()
        if not tok or tok in {"0", "+0", "-0", "0.0", "+0.0", "-0.0"}:
            continue
        try:
            if Fraction(tok) == 0:
                continue
        except (ValueError, ZeroDivisionError):
            pass
        return True
    return False


@lru_cache(maxsize=256)
def _cached_space_group(space_group_number: int) -> SpaceGroup:
    return SpaceGroup.from_int_number(int(space_group_number))


@lru_cache(maxsize=256)
def _centering_letter(space_group_number: int) -> str:
    return (_cached_space_group(int(space_group_number)).symbol[:1] or "P").upper()


@lru_cache(maxsize=256)
def _reciprocal_point_rotations(space_group_number: int) -> tuple[tuple[tuple[Fraction, Fraction, Fraction], ...], ...]:
    seen: set[tuple[tuple[int, int, int], ...]] = set()
    out: list[tuple[tuple[Fraction, Fraction, Fraction], ...]] = []
    for op in _cached_space_group(int(space_group_number)).symmetry_ops:
        rot = tuple(tuple(int(round(v)) for v in row) for row in op.rotation_matrix)
        if rot not in seen:
            seen.add(rot)
            out.append(transpose(inverse(rational_matrix(rot))))
    return tuple(out)


def _g_allowed(h: int, k: int, ell: int, centering: str) -> bool:
    letter = str(centering or "").strip()[:1].upper()
    if not letter:
        raise ValueError("reciprocal-lattice centering is required")
    if letter == "P":
        return True
    if letter == "I":
        return (h + k + ell) % 2 == 0
    if letter == "F":
        return (h % 2) == (k % 2) == (ell % 2)
    if letter == "A":
        return (k + ell) % 2 == 0
    if letter == "B":
        return (h + ell) % 2 == 0
    if letter == "C":
        return (h + k) % 2 == 0
    if letter == "R":
        return (2 * h + k + ell) % 3 == 0
    raise ValueError(f"unsupported reciprocal-lattice centering {centering!r}")


def _k_to_fractions(coords: Sequence[str | float | int | Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    if len(coords) != 3:
        raise ValueError("A reciprocal vector must contain exactly three components")
    vals: list[Fraction] = []
    for v in coords:
        if isinstance(v, Fraction):
            vals.append(v)
        elif isinstance(v, Integral):
            vals.append(Fraction(int(v), 1))
        elif isinstance(v, str):
            vals.append(Fraction(v.strip()))
        elif isinstance(v, Real):
            num = float(v)
            if not math.isfinite(num):
                raise ValueError(f"Coordinate must be finite, got {v!r}")
            vals.append(Fraction(repr(num)))
        else:
            raise TypeError(f"Unsupported reciprocal coordinate: {v!r}")
    return vals[0], vals[1], vals[2]


def _fraction_matrix_vector(matrix, vector):
    return tuple(sum(matrix[r][c] * vector[c] for c in range(3)) for r in range(3))


def _k_equivalent_exact(left: tuple[Fraction, Fraction, Fraction], right: tuple[Fraction, Fraction, Fraction], centering: str) -> bool:
    delta = tuple(a - b for a, b in zip(left, right, strict=True))
    return all(v.denominator == 1 for v in delta) and _g_allowed(int(delta[0]), int(delta[1]), int(delta[2]), centering)


def _k_score_exact(v: tuple[Fraction, Fraction, Fraction]) -> tuple:
    return sum(x < 0 or x > 1 for x in v), sum(x < 0 for x in v), sum(abs(x) for x in v)


def _canonical_k_exact(vector: tuple[Fraction, Fraction, Fraction], centering: str, max_g: int = 2) -> tuple[Fraction, Fraction, Fraction]:
    best, best_score = vector, _k_score_exact(vector)
    rng = range(-max_g, max_g + 1)
    for h in rng:
        for k in rng:
            for ell in rng:
                if _g_allowed(h, k, ell, centering):
                    cand = (vector[0] + h, vector[1] + k, vector[2] + ell)
                    if (sc := _k_score_exact(cand)) < best_score:
                        best, best_score = cand, sc
    return best


def _zero_one_flips_exact(v: tuple[Fraction, Fraction, Fraction]) -> list[tuple[Fraction, Fraction, Fraction]]:
    out = []
    for idx, val in enumerate(v):
        if val in {Fraction(0), Fraction(1)}:
            fl = list(v)
            fl[idx] = Fraction(1) if val == 0 else Fraction(0)
            out.append((fl[0], fl[1], fl[2]))
    return out


@lru_cache(maxsize=4096)
def _k_star_fraction_vectors_cached(k0: tuple[Fraction, Fraction, Fraction], parent_sg: int) -> tuple[tuple[Fraction, Fraction, Fraction], ...]:
    centering = _centering_letter(parent_sg)
    arms: list[tuple[Fraction, Fraction, Fraction]] = [k0]
    for rot in _reciprocal_point_rotations(parent_sg):
        kp = _canonical_k_exact(_fraction_matrix_vector(rot, k0), centering)
        if not any(_k_equivalent_exact(kp, s, centering) for s in arms):
            arms.append(kp)

    ordered: list[tuple[Fraction, Fraction, Fraction]] = []

    def _add(vec: tuple[Fraction, Fraction, Fraction]) -> None:
        if any(_k_equivalent_exact(vec, s, centering) for s in ordered):
            return
        for arm in arms:
            if _k_equivalent_exact(vec, arm, centering):
                ordered.append(arm)
                return

    _add(k0)
    i = 0
    while i < len(ordered):
        for flip in _zero_one_flips_exact(ordered[i]):
            _add(flip)
        i += 1
    ordered.extend(sorted(a for a in arms if not any(_k_equivalent_exact(a, s, centering) for s in ordered)))
    return tuple(ordered or [k0])


def k_star_fraction_vectors(k_coordinates: Sequence[str | float | int | Fraction], parent_sg: int) -> list[tuple[Fraction, Fraction, Fraction]]:
    if not k_coordinates:
        return [(Fraction(0), Fraction(0), Fraction(0))]
    return list(_k_star_fraction_vectors_cached(_k_to_fractions(k_coordinates), int(parent_sg)))


@dataclass(frozen=True)
class ActiveKStarResolution:
    """Auditable resolution of a source column's usable k-star support."""

    coordinates: tuple[tuple[str, str, str], ...]
    resolution_kind: str
    active_class_count: int
    compatible_class_count: int

    def __post_init__(self) -> None:
        if self.resolution_kind not in {"exact_column_support", "compatible_envelope"}:
            raise ValueError("unknown active k-star resolution kind")
        if self.active_class_count <= 0:
            raise ValueError("active k-star resolution requires an active class")
        if self.compatible_class_count < self.active_class_count:
            raise ValueError("active k-star resolution cannot contain fewer compatible than active classes")
        expected = "exact_column_support" if self.compatible_class_count == self.active_class_count else "compatible_envelope"
        if self.resolution_kind != expected:
            raise ValueError("active k-star resolution kind disagrees with class counts")


def resolve_active_k_star_coordinates(
    k_coordinates: Sequence[str | float | int | Fraction],
    parent_sg: int,
    direction_selector: str,
    source_column_index: int,
    *,
    subgroup_translation_lattice: Sequence[Sequence[str | float | int | Fraction]] | None = None,
) -> ActiveKStarResolution:
    """Resolve exact support, or a conservative compatible-arm envelope."""
    star = k_star_fraction_vectors(k_coordinates, parent_sg)
    centering = _centering_letter(parent_sg)
    classes: list[list[tuple[Fraction, Fraction, Fraction]]] = []
    remaining = list(star)
    while remaining:
        seed = remaining.pop(0)
        neg = tuple(-v for v in seed)
        conjs = [a for a in remaining if _k_equivalent_exact(a, neg, centering)]
        classes.append([seed, *conjs])
        remaining = [a for a in remaining if a not in conjs]

    matrix = direction_coefficient_matrix(direction_selector)
    col = int(source_column_index)
    if col < 0 or col >= len(matrix[0]):
        raise ValueError("source column is outside the exact VECTOR parameter basis")
    if len(matrix) % len(classes) != 0:
        raise ValueError("VECTOR component count cannot be partitioned over conjugate k-star classes")
    cpc = len(matrix) // len(classes)
    active_cnt = sum(1 for ci in range(len(classes)) if any(matrix[r][col] for r in range(ci * cpc, (ci + 1) * cpc)))
    if active_cnt == 0:
        raise ValueError("source column has no active k-star arm")

    if subgroup_translation_lattice is None:
        if len(classes) != 1 or active_cnt != 1:
            raise ValueError("multi-class active k-star resolution requires the exact child primitive translation lattice")
        compat = classes
    else:
        if len(subgroup_translation_lattice) != 3 or any(len(r) != 3 for r in subgroup_translation_lattice):
            raise ValueError("child primitive translation lattice must be 3x3")
        trs = tuple(tuple(Fraction(str(v)) for v in r) for r in subgroup_translation_lattice)
        compat = [
            arms for arms in classes
            if all(sum(arm[i] * tr[i] for i in range(3)).denominator == 1 for arm in arms for tr in trs)
        ]
        if len(compat) < active_cnt:
            raise ValueError("child translation lattice has fewer compatible k-star classes than the exact VECTOR requires")

    active = [arm for arms in compat for arm in arms]
    return ActiveKStarResolution(
        coordinates=tuple(tuple(str(v) for v in arm) for arm in active),
        resolution_kind="exact_column_support" if len(compat) == active_cnt else "compatible_envelope",
        active_class_count=active_cnt,
        compatible_class_count=len(compat),
    )


def active_k_star_coordinates(
    k_coordinates: Sequence[str | float | int | Fraction],
    parent_sg: int,
    direction_selector: str,
    source_column_index: int,
    *,
    subgroup_translation_lattice: Sequence[Sequence[str | float | int | Fraction]] | None = None,
) -> tuple[tuple[str, str, str], ...]:
    return resolve_active_k_star_coordinates(
        k_coordinates, parent_sg, direction_selector, source_column_index,
        subgroup_translation_lattice=subgroup_translation_lattice,
    ).coordinates


def k_star_tuples(k_coordinates: Sequence[str | float], parent_sg: int) -> list[str]:
    ordered = k_star_fraction_vectors(k_coordinates, parent_sg)
    return [format_tuple(k_coordinates), *(format_tuple(arm) for arm in ordered[1:])]


@lru_cache(maxsize=4096)
def _ordered_real_arms(star: tuple[tuple[str, ...], ...], parent_sg: int) -> tuple[str, ...]:
    """Retain the first representative of each ±k pair in ISO order."""
    centering = _centering_letter(parent_sg)
    arms = [_k_to_fractions(arm) for arm in star]
    orbit = k_star_fraction_vectors(arms[0], parent_sg)
    remaining = list(orbit)
    representatives = []
    for arm in arms:
        idx = next((i for i, v in enumerate(remaining) if _k_equivalent_exact(arm, v, centering)), None)
        if idx is None:
            raise ValueError("ISO star has repeated or incompatible arms at the selected k parameters")
        remaining.pop(idx)
        if not any(_k_equivalent_exact(tuple(-v for v in arm), prev, centering) for prev in representatives):
            representatives.append(arm)
    if remaining:
        raise ValueError("ISO star omits reciprocal point-group images")
    return tuple(format_tuple(arm) for arm in representatives)


def format_k_active(
    opd_dir_raw: str,
    k_coordinates: Sequence[str | float],
    parent_sg: int | None = None,
    k_active_raw: str | None = None,
    *,
    iso_star: tuple[tuple[str, ...], ...] = (),
) -> str:
    if k_active_raw:
        text = k_active_raw.strip()
        return text if text.startswith(" ") else f" {text}"
    star = _ordered_real_arms(iso_star, parent_sg or 1) if iso_star else k_star_tuples(k_coordinates, parent_sg or 1)
    inner = (opd_dir_raw or "").strip()
    if inner.startswith("(") and inner.endswith(")"):
        inner = inner[1:-1]
    arms = inner.split(";") if inner else [""]
    if iso_star and inner and len(arms) != len(star):
        raise ValueError("OPD block count does not match the ordered real k-star")
    if len(arms) <= 1 or len(star) == 1:
        return " " + star[0]
    if len(arms) == len(star):
        active = [star[i] for i, arm in enumerate(arms) if _opd_arm_nonzero(arm)] or [star[0]]
        return " " + ",".join(active)
    active = [star[i] for i, arm in enumerate(arms) if i < len(star) and _opd_arm_nonzero(arm)] or list(star)
    return " " + ",".join(active)


def official_method1_fields(
    *,
    irrep_label: str,
    opd_symbol: str,
    opd_dir_raw: str,
    space_group_number: int,
    space_group_symbol: str,
    basis_raw: str,
    origin_raw: str,
    size: int,
    subgroup_index: int,
    k_coordinates: Sequence[str | float] | None = None,
    parent_sg: int | None = None,
    k_active_raw: str | None = None,
    basis_vectors: Sequence[Sequence[float]] | None = None,
    origin: Sequence[float] | None = None,
) -> dict[str, str | int]:
    direction = opd_dir_raw.strip() if opd_dir_raw else "(a)"
    number, symbol = int(space_group_number), (space_group_symbol or "").strip()
    return {
        "irrep": (irrep_label or "").strip(),
        "opd": (opd_symbol or "").strip(),
        "dir": direction,
        "space_group_number": number,
        "space_group_symbol": symbol,
        "sg": f"{number} {symbol}".strip(),
        "basis": f"{{{format_basis(basis_vectors or [], basis_raw)}}}",
        "origin": format_tuple(origin or [0, 0, 0], origin_raw),
        "s": int(size),
        "i": int(subgroup_index),
        "k_active": format_k_active(direction, k_coordinates or ["0", "0", "0"], parent_sg, k_active_raw).strip(),
    }


def _render_opd_body(fields: dict[str, str | int], pad_opd: bool) -> str:
    opd = f"{fields['opd']!s:<{_OPD_WIDTH}s}" if pad_opd else f"{fields['opd']!s} "
    return (
        f"{opd}{fields['dir']} {int(fields['space_group_number']):>3d} "
        f"{fields['space_group_symbol']}, basis={fields['basis']}, origin={fields['origin']}, "
        f"s={fields['s']}, i={fields['i']}, k-active= {fields['k_active']}"
    )


def format_opd_line_body(*, pad_opd: bool = True, irrep_label: str = "", **kwargs) -> str:
    return _render_opd_body(official_method1_fields(irrep_label=irrep_label, **kwargs), pad_opd)


def format_opd_line(**kwargs) -> str:
    fields = official_method1_fields(**kwargs)
    return f"{fields['irrep']!s:<{_IRREP_WIDTH}s}{_render_opd_body(fields, pad_opd=True)}"
