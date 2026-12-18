"""Text parsers for ISOTROPY ``iso`` (v9.6.1, ``SCREEN 200``) and ``findsym`` outputs."""
import re
from collections import Counter
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from typing import Any

_RATIONAL_LITERAL = r"(?:\d+(?:/\d+)?|(?:\d+\.\d*|\.\d+))"
_CONST_TERM_RE = re.compile(_RATIONAL_LITERAL)
_KOORD_COMPONENT_RE = re.compile(r"^[+-]?[0-9a-zA-Z/+-]+$")
_IRREP_LABEL_RE = re.compile(r"^m?[A-Z]{1,3}\d{1,2}[+-]?(?:[A-Z]{1,3}\d{1,2}[+-]?)?$")
_SUBGROUP_ROW_RE = re.compile(
    r"^\s*(?P<sg>\d+)\s+(?P<symbol>\S+)\s+(?:(?P<max>yes|no)\s+)?"
    r"(?P<index>\d+)\s+(?P<size>\d+)\s+(?P<dir>\S+)\s+"
    r"(?P<dirvec>\([^()]*\))\s+(?P<basis>\([^()]*\)(?:,\([^()]*\)){2})\s+"
    r"(?P<origin>\([^()]*\))\s*$"
)
_DOMAIN_ROW_RE = re.compile(
    r"^\s*(?P<domain>\d+)\s+(?P<gen>\([^()]*\))\s+(?P<sg>\d+)\s+(?P<symbol>\S+)"
    r"(?:\s+(?P<index>\d+))?\s+(?:(?P<dir>\S+)\s+)?"
    r"(?P<dirvec>\([^()]*\))\s+(?P<basis>\([^()]*\)(?:,\([^()]*\)){2})\s+"
    r"(?P<origin>\([^()]*\))\s*$"
)
_BUSH_HEADER_RE = re.compile(r"^\s*(?P<irrep>\S+)\s+(?P<dir>\S+)\s+(?P<wyckoff>[a-z])\s+\((?P<point>[^()]*)\)\s+(?P<disp>.*)$")
_BUSH_CONT_RE = re.compile(r"^\s+\((?P<point>[^()]*)\)\s+(?P<disp>.*)$")
_INVARIANT_DIRECTION_WITH_K_RE = re.compile(
    r"^\s*(?P<irrep>\S+)\s+(?:(?P<k_parameters>(?!\()[^\s]+)\s+)?"
    r"(?P<k_coordinates>\([^()]*\))\s+(?P<direction>\([^()]*\))\s+"
    r"(?P<sg>\d+)\s+(?P<symbol>\S+)\s+(?P<size>\d+)\s*$"
)
_INVARIANT_DIRECTION_RE = re.compile(
    r"^\s*(?P<irrep>\S+)\s+(?P<direction>\([^()]*\))\s+(?P<sg>\d+)\s+(?P<symbol>\S+)\s+(?P<size>\d+)\s*$"
)
_ENGINEERING_STRAIN_BASIS = ("xx", "yy", "zz", "yz", "xz", "xy")
_MACROSCOPIC_ROW_RE = re.compile(r"^\s*(?P<irrep>\S+)\s{2,}(?P<expressions>\S.*)\s*$")
_MICRO_HEADER_WITH_DIRECTION_RE = re.compile(
    r"^\s*(?P<irrep>\S+)\s+(?P<direction>\S+)\s+(?P<wyckoff>[a-z])\s+"
    r"(?P<site_irrep>\S+)\s+\((?P<point>[^()]*)\)\s+(?P<disp>.*)$"
)
_MICRO_HEADER_RE = re.compile(
    r"^\s*(?P<irrep>\S+)\s+(?P<wyckoff>[a-z])\s+(?P<site_irrep>\S+)\s+"
    r"\((?P<point>[^()]*)\)\s+(?P<disp>.*)$"
)
_MICRO_CONT_RE = re.compile(r"^\s+\((?P<point>[^()]*)\)\s+(?P<disp>.*)$")
_SITE_CHARACTER_ROW_RE = re.compile(r"^(?P<wyckoff>[a-z]+)\s+(?P<point_group>\S+)\s+(?P<body>\(.*)$")
_SITE_OPERATION_RE = re.compile(r"\((?P<label>[^|()]+)\|(?P<translation>[^()]*)\)")
_SITE_CHARACTER_VALUE_RE = re.compile(r"(?P<label>[^,\s]+)\s+(?P<value>[+-]?\d+(?:/\d+)?)\s*(?:,|$)")


def k_coordinate_parameters(coordinates) -> list[str]:
    """Distinct independent variable names, not coordinate expressions."""
    return sorted({n for c in coordinates for n in re.findall(r"[A-Za-z][A-Za-z0-9_]*", str(c))})


def parse_affine_coordinate(component: str, parameter_names) -> tuple[tuple[Fraction, ...], Fraction] | None:
    """Parse a rational affine coordinate, rejecting products and unknown names."""
    names = tuple(str(n).strip() for n in parameter_names)
    if len(set(names)) != len(names) or any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", n) for n in names):
        return None
    text = re.sub(r"\s+", "", str(component))
    if not text:
        return None
    signed = text if text[0] in "+-" else f"+{text}"
    terms = re.findall(r"[+-][^+-]+", signed)
    if not terms or "".join(terms) != signed:
        return None
    coeffs, offset = [Fraction(0)] * len(names), Fraction(0)
    param_res = [re.compile(rf"(?:(?P<coefficient>{_RATIONAL_LITERAL})\*?)?{re.escape(n)}") for n in names]
    for term in terms:
        sign, body = (-1 if term[0] == "-" else 1), term[1:]
        if _CONST_TERM_RE.fullmatch(body):
            offset += sign * Fraction(body)
            continue
        for idx, pat in enumerate(param_res):
            if m := pat.fullmatch(body):
                raw = m.group("coefficient")
                coeffs[idx] += sign * (Fraction(raw) if raw else 1)
                break
        else:
            return None
    return tuple(coeffs), offset


def parse_affine_k_component(component: str, param_name: str) -> tuple[Fraction, Fraction] | None:
    """One-variable view of the shared exact affine-coordinate parser."""
    res = parse_affine_coordinate(component, (param_name,))
    return None if res is None else (res[0][0], res[1])


def extract_section(text: str, start_marker: str, end_marker: str | None = None) -> str:
    """Extract text between start_marker (inclusive) and end_marker (exclusive)."""
    lines = text.splitlines()
    start_idx = next((i for i, l in enumerate(lines) if start_marker in l), None)
    if start_idx is None:
        return ""
    if end_marker is None:
        return "\n".join(lines[start_idx:])
    end_idx = next((j for j in range(start_idx + 1, len(lines)) if end_marker in lines[j]), len(lines))
    return "\n".join(lines[start_idx:end_idx])


def parse_floats(line: str) -> list[float]:
    return [float(x) for x in re.findall(r"-?\d+\.?\d*(?:[eE][+-]?\d+)?", line)]


def parse_space_group_number(text: str) -> int | None:
    m = re.search(r"Space Group:?\s+(\d+)", text)
    return int(m.group(1)) if m else None


def parse_wyckoff_sites(text: str) -> list[dict]:
    """Parse findsym Wyckoff positions (compatible with v6 and v7 output)."""
    sites: list[dict] = []
    in_section, current = False, None
    for line in text.splitlines():
        s = line.strip()
        if m := re.match(r"^Wyckoff position\s+([a-z])(?:\s+\(([^)]*)\))?(.*)$", s):
            in_section = True
            params = {k: float(v) for k, v in re.findall(r"\b([xyz])\s*=\s*([-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?)", m.group(3))}
            current = {"wyckoff_letter": m.group(1), "output_label": (m.group(2) or "").strip(), "parameters": params, "atoms": []}
            sites.append(current)
            continue
        if in_section and current is not None and re.match(r"^\s*\d+\s+\w", s):
            parts = s.split()
            if len(parts) >= 5:
                current["atoms"].append({"index": int(parts[0]), "position": [float(parts[1]), float(parts[2]), float(parts[3])], "occupancy": float(parts[4])})
        if in_section and s.startswith("---"):
            break
    return sites


def parse_subgroup_list(text: str) -> list[dict]:
    subgroups, in_table = [], False
    for line in text.splitlines():
        s = line.strip()
        if re.match(r"^\s*\d+\s+\d+\s+[A-Z]", s):
            in_table = True
            parts = s.split()
            if len(parts) >= 3:
                subgroups.append({"index": int(parts[0]), "space_group_number": int(parts[1]), "space_group_symbol": parts[2]})
        elif in_table and s == "":
            break
    return subgroups


def parse_fraction(token: str) -> float:
    token = token.strip()
    if not token:
        raise ValueError("empty numeric token")
    if "/" in token:
        num, den = token.split("/", 1)
        return float(num) / float(den)
    return float(token)


def parse_vector_token(token: str, letter_value: float = 1.0) -> list[float]:
    inner = token.strip().strip("()").strip().replace(";", ",")
    if not inner:
        return []
    # This preview evaluates every free parameter at the same value. Preserve
    # the full symbolic selector separately for rank and support decisions.
    components = inner.split(",")
    names = k_coordinate_parameters(components)
    out: list[float] = []
    for component in components:
        parsed = parse_affine_coordinate(component, names)
        if parsed is None:
            raise ValueError(f"invalid OPD component {component!r}")
        coeffs, offset = parsed
        out.append(float(offset) + float(sum(coeffs)) * letter_value)
    return out


def parse_coords_token(token: str) -> list[float]:
    inner = token.strip().strip("()").strip()
    if not inner:
        return []
    return [0.0 if re.search(r"[a-zA-Z]", p) else parse_fraction(p) for raw in inner.split(",") if (p := raw.strip())]


def parse_basis_token(token: str) -> list[list[float]]:
    return [row for m in re.finditer(r"\(([^()]*)\)", token) if (row := parse_coords_token(m.group(0)))]


def _is_kpoint_label(token: str) -> bool:
    return bool(re.fullmatch(r"[A-Za-z]{1,3}", token))


def parse_kpoint_table(text: str) -> list[dict[str, Any]]:
    kpoints: list[dict[str, Any]] = []
    # SHOW STAR wraps only the last column. Keep the ISO order since it
    # identifies the semicolon-separated blocks of a physical direction.
    for line in re.sub(r",\s*\n[ \t]+(?=\()", ",", text).splitlines():
        parts = line.strip().split()
        if len(parts) < 2 or not _is_kpoint_label(parts[0]):
            continue
        columns = "".join(parts[1:])
        first, sep, rest = columns.partition(")")
        coords = first.lstrip("(").split(",")
        if len(coords) != 3 or not all(_KOORD_COMPONENT_RE.match(c) for c in coords):
            continue
        params = k_coordinate_parameters(coords)
        kpoints.append({"label": parts[0], "coordinates": coords, "parameters": params, "is_special": not params})
        if sep and rest:
            arms = tuple(tuple(v.split(",")) for v in re.findall(r"\(([^()]*)\)", rest))
            if (not arms or arms[0] != tuple(coords) or any(len(a) != 3 for a in arms)
                    or ",".join("(" + ",".join(a) + ")" for a in arms) != rest):
                raise ValueError(f"invalid ISO star for {parts[0]}")
            kpoints[-1]["star"] = arms
    return kpoints


def parse_irrep_table(text: str, *, require_active: bool = False) -> list[dict[str, Any]]:
    """Read ISO's named columns. A missing activity column conveys no selection."""
    irreps: list[dict[str, Any]] = []
    fields: list[str] = []
    for source in text.splitlines():
        line = source.strip().lstrip("*").strip()
        if not line:
            continue
        header = re.fullmatch(r"Irrep(?:\s+\(ML\))?\s+(.+)", line, re.I)
        if header:
            fields = re.sub(r"\bk\s+vector\b", "k-vector", header[1].lower()).split()
            if (len(set(fields)) != len(fields) or "dim" not in fields
                    or (require_active and "active" not in fields)):
                raise ValueError(f"invalid ISO irrep header: {line!r}")
            continue
        if not fields:
            continue
        # A parenthesized k-vector can contain spaces. Lan and Lif are
        # multiplicities, independent of both Dim and the Active flag.
        label, *values = re.findall(r"\([^()]*\)|\S+", line)
        if not _IRREP_LABEL_RE.fullmatch(label) or len(values) != len(fields):
            raise ValueError(f"invalid ISO irrep row: {line!r}")
        row = dict(zip(fields, values))
        if not row["dim"].isascii() or not row["dim"].isdigit():
            raise ValueError(f"invalid ISO irrep dimension: {line!r}")
        dim = int(row["dim"])
        # Finite point group induction gives dim_C <= |P| <= 48.
        # Realification can double this; no magnetic spinor assumption.
        if not 1 <= dim <= 96:
            if require_active:
                raise ValueError(f"unsupported ISO irrep dimension: {dim}")
            continue
        active = None
        if "active" in row:
            if row["active"].lower() not in {"yes", "no"}:
                raise ValueError(f"invalid ISO Active value: {line!r}")
            active = row["active"].lower() == "yes"
        irreps.append({"label": label, "dimension": dim, "active": active})
    if require_active and not fields:
        raise ValueError("missing ISO Dim/Active table")
    return irreps


def _isotropy_records(text: str):
    """SCREEN wraps the last column, even halfway through a rational number."""
    pending = ""
    start = re.compile(r"^\s*\d+\s+\S+\s+(?:(?:yes|no)\s+)?\d+\s+\d+\s+\S+\s+\(")
    for line in text.splitlines():
        if pending:
            if not re.fullmatch(r"\s+[-+0-9,./)]+", line):
                raise ValueError(f"incomplete ISO subgroup row: {pending!r}")
            line = pending + line.strip()
        elif not start.match(line):
            continue
        if match := _SUBGROUP_ROW_RE.fullmatch(line):
            pending = ""
            yield match
        else:
            pending = line.rstrip()
    if pending:
        raise ValueError(f"incomplete ISO subgroup row: {pending!r}")


def _resolve_fixed_width_directions(rows: list[dict[str, Any]]) -> None:
    """Recover display ordinals only in a complete, sequential ISO family.

    A four-column Dir field can truncate the rightmost digits. Never use
    a colliding prefix as an unambiguous selector for a new calculation.
    """
    families: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        if m := re.fullmatch(r"(\d+D|[A-Z]+)\d+", row["opd_symbol"]):
            families.setdefault(m[1], []).append(row)
    for prefix, group in families.items():
        counts = Counter(row["opd_symbol"] for row in group)
        if not any(len(label) == 4 and count > 1 for label, count in counts.items()):
            continue
        for number, row in enumerate(group, 1):
            label = f"{prefix}{number}"
            if row["opd_symbol"] != label[:4]:
                raise ValueError(f"ambiguous ISO direction family {prefix!r}")
            row["ambiguous_iso_symbol"] = counts[row["opd_symbol"]] > 1 or len(label) > 4
            row["opd_symbol"] = label


def parse_subgroup_table(text: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for m in _isotropy_records(text):
        dirvec, basis, origin = m.group("dirvec"), m.group("basis"), m.group("origin")
        rows.append({
            "space_group_number": int(m.group("sg")),
            "space_group_symbol": m.group("symbol"),
            "is_maximal": (m.group("max") or "no") == "yes",
            "subgroup_index": int(m.group("index")),
            "size": int(m.group("size")),
            "opd_symbol": m.group("dir"),
            "opd_vector": parse_vector_token(dirvec.replace(";", ",")),
            "opd_dir_raw": dirvec,
            "basis_vectors": parse_basis_token(basis),
            "basis_raw": basis,
            "origin": parse_coords_token(origin),
            "origin_raw": origin,
        })
    _resolve_fixed_width_directions(rows)
    return rows


def parse_domain_table(text: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    fb_index: int | None = None
    fb_dir: str | None = None
    fb_dirvec: list[float] = []
    for line in text.splitlines():
        if not (m := _DOMAIN_ROW_RE.match(line)):
            continue
        index = int(m.group("index")) if m.group("index") else fb_index
        dir_sym = m.group("dir") or fb_dir or ""
        dirvec = parse_vector_token(m.group("dirvec")) if m.group("dirvec") else fb_dirvec
        if m.group("index"):
            fb_index, fb_dir, fb_dirvec = index, dir_sym, dirvec
        rows.append({
            "domain_number": int(m.group("domain")),
            "generator": m.group("gen"),
            "space_group_number": int(m.group("sg")),
            "space_group_symbol": m.group("symbol"),
            "subgroup_index": index,
            "opd_symbol": dir_sym,
            "opd_dir_raw": m.group("dirvec"),
            "opd_vector": dirvec,
            "basis_vectors": parse_basis_token(m.group("basis")),
            "origin": parse_coords_token(m.group("origin")),
        })
    return rows


def _parse_disp_tokens(disp_text: str) -> list[list[float]]:
    return [v for m in re.finditer(r"\(([^()]*)\)", disp_text) if (v := parse_coords_token(m.group(0)))]


def parse_bush_table(text: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("Irrep"):
            continue
        if m := _BUSH_HEADER_RE.match(line):
            current = {
                "irrep_label": m.group("irrep"), "opd_symbol": m.group("dir"),
                "wyckoff_letter": m.group("wyckoff"), "point": parse_coords_token(m.group("point")),
                "point_raw": m.group("point").strip("()").split(","),
                "displacements": _parse_disp_tokens(m.group("disp")),
            }
            rows.append(current)
        elif (m := _BUSH_CONT_RE.match(line)) and current is not None:
            rows.append({
                "irrep_label": current["irrep_label"], "opd_symbol": current["opd_symbol"],
                "wyckoff_letter": current["wyckoff_letter"], "point": parse_coords_token(m.group("point")),
                "point_raw": m.group("point").strip("()").split(","),
                "displacements": _parse_disp_tokens(m.group("disp")),
            })
    return rows


def parse_invariant_direction_table(text: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for line in text.splitlines():
        m = _INVARIANT_DIRECTION_WITH_K_RE.match(line) or _INVARIANT_DIRECTION_RE.match(line)
        if m is None:
            continue
        g = m.groupdict()
        k_params = tuple(v for p in str(g.get("k_parameters") or "").split(",") if (v := p.strip()))
        k_coords = tuple(v for p in str(g.get("k_coordinates") or "").strip("()").split(",") if (v := p.strip()))
        row: dict[str, Any] = {
            "irrep_label": m.group("irrep"), "direction_raw": m.group("direction"),
            "subgroup_number": int(m.group("sg")), "subgroup_symbol": m.group("symbol"),
            "size": int(m.group("size")),
        }
        if k_params or k_coords:
            row["k_parameters"], row["k_coordinates"] = k_params, k_coords
        rows.append(row)
    return rows


def parse_symbolic_tensor_expression(
    expression: str,
    coefficient_basis: tuple[str, ...] = _ENGINEERING_STRAIN_BASIS,
) -> dict[str, Any]:
    """Resolve one ISO tensor expression without inventing exact radicals."""
    raw = str(expression).strip()
    compact = re.sub(r"\s+", "", raw)
    basis = tuple(coefficient_basis)

    def _unresolved(reason: str) -> dict[str, Any]:
        return {"expression_raw": raw, "coefficient_basis": basis, "coefficients": None, "quality": "unresolved", "reason": reason}

    if not compact:
        return _unresolved("empty_tensor_expression")
    sym_pat = "|".join(re.escape(s) for s in sorted(set(basis), key=len, reverse=True))
    num = r"(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?"
    term_re = re.compile(rf"(?P<sign>[+-]?)(?P<number>{num}(?:/{num})?)?(?P<symbol>{sym_pat})")

    values: dict[str, Fraction | Decimal] = {s: Fraction(0) for s in basis}
    saw_dec, offset = False, 0
    while offset < len(compact):
        m = term_re.match(compact, offset)
        if m is None:
            return _unresolved("unsupported_tensor_expression")
        tok, sign = m.group("number") or "1", (-1 if m.group("sign") == "-" else 1)
        try:
            if "." in tok or "e" in tok.lower():
                coeff: Fraction | Decimal = (
                    Decimal(tok.split("/", 1)[0]) / Decimal(tok.split("/", 1)[1]) if "/" in tok else Decimal(tok)
                )
                saw_dec = True
            else:
                coeff = Fraction(tok)
        except (InvalidOperation, ValueError, ZeroDivisionError):
            return _unresolved("invalid_tensor_coefficient")
        coeff *= sign
        sym = m.group("symbol")
        prev = values[sym]
        if isinstance(prev, Decimal) or isinstance(coeff, Decimal):
            p_dec = prev if isinstance(prev, Decimal) else Decimal(prev.numerator) / Decimal(prev.denominator)
            c_dec = coeff if isinstance(coeff, Decimal) else Decimal(coeff.numerator) / Decimal(coeff.denominator)
            values[sym], saw_dec = p_dec + c_dec, True
        else:
            values[sym] = prev + coeff
        offset = m.end()

    if saw_dec:
        coeffs = tuple(v if isinstance(v, Decimal) else Decimal(v.numerator) / Decimal(v.denominator) for v in (values[s] for s in basis))
        quality = "printed_decimal"
    else:
        coeffs, quality = tuple(values[s] for s in basis), "exact_rational"
    return {"expression_raw": raw, "coefficient_basis": basis, "coefficients": coeffs, "quality": quality, "reason": None}


def parse_macroscopic_tensor_blocks(
    text: str,
    coefficient_basis: tuple[str, ...] = _ENGINEERING_STRAIN_BASIS,
) -> list[dict[str, Any]]:
    blocks: list[dict[str, Any]] = []
    active, current_irrep = False, None
    for line in text.splitlines():
        if "Irrep (ML) Basis Functions" in line:
            active, current_irrep = True, None
            continue
        if not active:
            continue
        s = line.strip()
        if s == "*":
            active, current_irrep = False, None
            continue
        if not s:
            continue
        if m := _MACROSCOPIC_ROW_RE.match(line):
            current_irrep, payload = m.group("irrep"), m.group("expressions")
        elif line[:1].isspace() and current_irrep is not None:
            payload = s
        else:
            raise ValueError(f"malformed macroscopic tensor row {line!r}")
        exprs = [item.strip() for item in payload.split(",")]
        if not exprs or any(not item for item in exprs):
            raise ValueError("macroscopic tensor row contains an empty component")
        blocks.append({
            "global_irrep": current_irrep,
            "source_order": len(blocks),
            "components": [parse_symbolic_tensor_expression(item, coefficient_basis) for item in exprs],
        })
    return blocks


def _printed_half_step(token: str) -> Fraction:
    v = token.strip()
    if "/" in v or ("." not in v and "e" not in v.lower()):
        return Fraction(0)
    return Fraction(Decimal("0.5").scaleb(Decimal(v).as_tuple().exponent))


def _exact_vector_tokens(text: str) -> tuple[tuple[tuple[Fraction, Fraction, Fraction], ...], tuple[tuple[Fraction, Fraction, Fraction], ...]]:
    vectors: list[tuple[Fraction, Fraction, Fraction]] = []
    half_steps: list[tuple[Fraction, Fraction, Fraction]] = []
    for m in re.finditer(r"\(([^()]*)\)", text):
        tokens = tuple(p.strip() for p in m.group(1).split(","))
        if len(tokens) != 3:
            raise ValueError("microscopic displacement vector must have three components")
        try:
            vec = tuple(Fraction(t) for t in tokens)
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError(f"non-rational microscopic displacement vector {m.group(0)!r}") from exc
        vectors.append(vec)  # type: ignore[arg-type]
        half_steps.append(tuple(_printed_half_step(t) for t in tokens))  # type: ignore[arg-type]
    return tuple(vectors), tuple(half_steps)


def parse_microscopic_vector_blocks(text: str) -> list[dict[str, Any]]:
    blocks: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("Irrep") or s == "*":
            continue
        if m := (_MICRO_HEADER_WITH_DIRECTION_RE.match(line) or _MICRO_HEADER_RE.match(line)):
            g = m.groupdict()
            pt = tuple(p.strip() for p in g["point"].split(","))
            if len(pt) != 3:
                raise ValueError("microscopic representative point must have three components")
            vecs, steps = _exact_vector_tokens(g["disp"])
            if not vecs:
                raise ValueError("microscopic-vector block contains no displacement columns")
            current = {
                "global_irrep": g["irrep"], "direction_symbol": g.get("direction") or "",
                "wyckoff_letter": g["wyckoff"], "site_irrep": g["site_irrep"],
                "source_order": len(blocks),
                "rows": [{"point_raw": pt, "displacements": vecs, "displacement_half_steps": steps}],
            }
            blocks.append(current)
        elif (m := _MICRO_CONT_RE.match(line)) and current is not None:
            pt = tuple(p.strip() for p in m.group("point").split(","))
            if len(pt) != 3:
                raise ValueError("microscopic continuation point must have three components")
            vecs, steps = _exact_vector_tokens(m.group("disp"))
            if len(vecs) != len(current["rows"][0]["displacements"]):
                raise ValueError("microscopic-vector continuation row has inconsistent column count")
            current["rows"].append({"point_raw": pt, "displacements": vecs, "displacement_half_steps": steps})
    return blocks


def parse_wyckoff_character_tables(text: str) -> list[dict[str, Any]]:
    logical_rows: list[str] = []
    current: str | None = None
    for line in text.splitlines():
        s = line.strip()
        if _SITE_CHARACTER_ROW_RE.match(s):
            if current is not None:
                logical_rows.append(current)
            current = s
        elif current is not None and line[:1].isspace() and s and s != "*":
            current += " " + s
    if current is not None:
        logical_rows.append(current)

    tables: list[dict[str, Any]] = []
    for logical in logical_rows:
        header = _SITE_CHARACTER_ROW_RE.match(logical)
        if header is None:
            continue
        body = header.group("body")
        ops = list(_SITE_OPERATION_RE.finditer(body))
        if not ops:
            raise ValueError("Wyckoff character row contains no site operations")
        op_rows: list[dict[str, Any]] = []
        irrep_order: list[str] = []
        chars: dict[str, list[Fraction]] = {}
        for idx, op in enumerate(ops):
            tr_toks = tuple(p.strip() for p in op.group("translation").split(","))
            if len(tr_toks) != 3:
                raise ValueError("site-operation translation must have three components")
            op_rows.append({"point_operation": op.group("label").strip(), "translation": tuple(Fraction(t) for t in tr_toks)})
            end = ops[idx + 1].start() if idx + 1 < len(ops) else len(body)
            vals = list(_SITE_CHARACTER_VALUE_RE.finditer(body[op.end():end].strip(" ,")))
            if not vals:
                raise ValueError("site operation contains no character values")
            labels = [v.group("label") for v in vals]
            if idx == 0:
                irrep_order, chars = labels, {lb: [] for lb in labels}
            elif labels != irrep_order:
                raise ValueError("site character columns change order between operations")
            for v in vals:
                chars[v.group("label")].append(Fraction(v.group("value")))
        tables.append({
            "wyckoff_letter": header.group("wyckoff"), "point_group": header.group("point_group"),
            "operations": op_rows, "irreps": [{"label": lb, "characters": tuple(chars[lb])} for lb in irrep_order],
        })
    return tables


def detect_missing_subgroup_db(text: str) -> bool:
    return "Should the data base be added?" in text


def detect_blocked_generation(text: str) -> bool:
    return "parameters not selected for k vector" in text
