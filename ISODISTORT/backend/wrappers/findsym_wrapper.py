"""FINDSYM 封装 - 空间群识别与 Wyckoff 位置分析（v6/v7 输入文件调用）。"""
import ast
import operator
import re
import shlex
from dataclasses import dataclass, field
from fractions import Fraction

import numpy as np
from pymatgen.core import Structure

from backend.utils import OutputParseError, parse_space_group_number, parse_wyckoff_sites

from .base_wrapper import BaseWrapper

_BIN_OPS = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv}


@dataclass
class FindsymResult:
    """findsym 计算结果"""

    space_group_number: int
    space_group_symbol: str = ""
    wyckoff_sites: list[dict] = field(default_factory=list)
    lattice_params: tuple[float, ...] = ()
    origin: tuple[float, float, float] = ()
    basis_vectors: tuple[tuple[float, float, float], ...] = ()
    standardized_sites: list[dict] = field(default_factory=list)
    raw_output: str = ""


class FindsymSettingMismatchError(OutputParseError):
    """FINDSYM found the same group in a different basis and/or origin."""

    def __init__(self, result: FindsymResult, message: str):
        self.result = result
        super().__init__("findsym", message)


class FindsymWrapper(BaseWrapper):
    """FINDSYM 程序封装：给定晶格参数与原子坐标，识别空间群与 Wyckoff 位置。"""

    def __init__(self) -> None:
        super().__init__()
        self.binary = self.cfg.findsym_bin

    def identify(
        self, lattice_params: list[float], atom_types: list[str],
        atom_positions: list[list[float]], centering: str = "P", title: str = "findsym input",
    ) -> FindsymResult:
        if len(atom_types) != len(atom_positions):
            raise ValueError("atom_types 与 atom_positions 长度必须一致")
        if len(lattice_params) != 6:
            raise ValueError("lattice_params 必须为 [a,b,c,alpha,beta,gamma] 六元组")
        return self._parse_output(self.run_input_file(self.binary, self._build_input(lattice_params, atom_types, atom_positions, centering, title)))

    def standardize_wyckoff_orbits(self, structure: Structure, wyckoff_sites: list[dict], *, expected_space_group: int) -> list[dict]:
        """Return FINDSYM standard representatives for physical site orbits."""
        atom_types: list[str | None] = [None] * len(structure)
        for oi, site in enumerate(wyckoff_sites, start=1):
            for ai in site.get("equivalent_indices") or []:
                idx = int(ai)
                if not (0 <= idx < len(atom_types)):
                    raise OutputParseError("findsym", f"Wyckoff orbit contains invalid atom index {idx}")
                if atom_types[idx] is not None:
                    raise OutputParseError("findsym", f"atom {idx} belongs to more than one Wyckoff orbit")
                atom_types[idx] = str(oi)
        if any(v is None for v in atom_types):
            raise OutputParseError("findsym", f"Wyckoff orbits do not cover structure atoms {[i for i, v in enumerate(atom_types) if v is None]}")

        lat = structure.lattice
        result = self.identify(
            [float(lat.a), float(lat.b), float(lat.c), float(lat.alpha), float(lat.beta), float(lat.gamma)],
            [str(v) for v in atom_types], [list(map(float, s.frac_coords)) for s in structure],
            centering="P", title="ISODISTORT parent Wyckoff orbit standardization",
        )
        if result.space_group_number != int(expected_space_group):
            raise OutputParseError("findsym", f"space-group disagreement while standardizing parent orbits: spglib={expected_space_group}, FINDSYM={result.space_group_number}")
        if len(result.basis_vectors) != 3 or any(len(v) != 3 for v in result.basis_vectors):
            raise OutputParseError("findsym", "missing or invalid standard-setting basis transformation")
        if len(result.origin) != 3:
            raise OutputParseError("findsym", "missing or invalid standard-setting origin transformation")
        if not np.allclose(np.asarray(result.basis_vectors, dtype=float), np.eye(3), atol=1e-8, rtol=0.0):
            raise FindsymSettingMismatchError(result, "parent CIF is not in the FINDSYM standard basis; automatic whole-structure setting conversion is required")
        if not np.allclose(np.mod(np.asarray(result.origin, dtype=float), 1.0), np.zeros(3), atol=1e-8, rtol=0.0):
            raise FindsymSettingMismatchError(result, "parent CIF is not in the FINDSYM standard origin; automatic whole-structure setting conversion is required")

        by_orbit: dict[int, dict] = {}
        for std in result.standardized_sites:
            tok = str(std.get("atom_type") or "").strip()
            if not tok.isdigit():
                raise OutputParseError("findsym", f"unexpected standardized orbit token {tok!r}")
            oi = int(tok) - 1
            if oi in by_orbit:
                raise OutputParseError("findsym", f"duplicate standardized orbit token {tok!r}")
            by_orbit[oi] = std
        if set(by_orbit) != set(range(len(wyckoff_sites))):
            raise OutputParseError("findsym", "standardized Wyckoff orbit set does not match the input orbit set")

        metadata: list[dict] = []
        for oi, site in enumerate(wyckoff_sites):
            std = by_orbit[oi]
            if missing := {"representative_frac_coords", "symmform", "parameters"} - std.keys():
                raise OutputParseError("findsym", f"incomplete standardized Wyckoff metadata for orbit {site.get('orbit_id', oi)}: missing {sorted(missing)}")
            exp_let, exp_mult = str(site.get("wyckoff_letter") or ""), int(site.get("multiplicity") or 0)
            if std["wyckoff_letter"] != exp_let or int(std["multiplicity"]) != exp_mult:
                raise OutputParseError("findsym", f"Wyckoff identity disagreement for orbit {site.get('orbit_id', oi)}: spglib={exp_mult}{exp_let}, FINDSYM={std['multiplicity']}{std['wyckoff_letter']}")
            metadata.append({
                "standard_representative_frac_coords": list(std["representative_frac_coords"]),
                "standard_representative_symmform": std["symmform"],
                "standard_representative_parameters": dict(std.get("parameters") or {}),
                "standardization_source": "findsym",
            })
        return metadata

    @staticmethod
    def _build_input(lattice_params, atom_types, atom_positions, centering, title) -> str:
        a, b, c, alpha, beta, gamma = lattice_params
        lines = [
            "!useKeyWords", "!title", title, "!latticeParameters", f"{a} {b} {c} {alpha} {beta} {gamma}",
            "!unitCellCentering", centering, "!atomCount", str(len(atom_types)),
            "!atomType", " ".join(atom_types), "!atomPosition",
            *(f"{p[0]} {p[1]} {p[2]}" for p in atom_positions),
        ]
        return "\n".join(lines) + "\n"

    @staticmethod
    def _parse_output(text: str) -> FindsymResult:
        sg_num = parse_space_group_number(text)
        if sg_num is None:
            raise OutputParseError("findsym", "未找到空间群号")
        sym_m = re.search(r"Space Group:?\s+\d+\s+(\S+)\s+(\S+)", text)
        sg_symbol = sym_m.group(2) if sym_m else ""
        sites = parse_wyckoff_sites(text)
        lat_m = re.search(r"Lattice parameters.*?:\s*\n\s*([\d.\s]+)", text)
        lat_vals = [float(x) for x in lat_m.group(1).split()] if lat_m else []
        lattice_params = tuple(lat_vals) if len(lat_vals) == 6 else ()
        orig_m = re.search(r"^Origin at\s+([-+\d.eE]+)\s+([-+\d.eE]+)\s+([-+\d.eE]+)", text, re.MULTILINE)
        origin = tuple(float(orig_m.group(i)) for i in range(1, 4)) if orig_m else ()
        num = r"([-+\d.eE]+)"
        bm = re.search(rf"^Vectors a,b,c:\s*\n\s*{num}\s+{num}\s+{num}\s*\n\s*{num}\s+{num}\s+{num}\s*\n\s*{num}\s+{num}\s+{num}", text, re.MULTILINE)
        basis_vectors = tuple(tuple(float(bm.group(s + k)) for k in range(1, 4)) for s in (0, 3, 6)) if bm else ()

        std_sites = FindsymWrapper._parse_standardized_sites(text)
        unmatched = list(range(len(sites)))
        for std in std_sites:
            out_lbl = str(std.pop("_output_label", "") or "")
            mi = next((i for i in unmatched if out_lbl and str(sites[i].get("output_label") or "") == out_lbl), None)
            if mi is None:
                mi = next((i for i in unmatched if sites[i].get("wyckoff_letter") == std["wyckoff_letter"]), None)
            if mi is None:
                continue
            unmatched.remove(mi)
            parsed = sites[mi]
            std["parameters"] = dict(parsed.get("parameters") or {})
            std["input_atom_indices"] = [int(a["index"]) - 1 for a in parsed.get("atoms") or []]
            std["symmform"] = FindsymWrapper._absolute_symmform(std["representative_frac_coords"], std.pop("symmform_delta"), std["parameters"])
        return FindsymResult(sg_num, sg_symbol, sites, lattice_params, origin, basis_vectors, std_sites, text)

    @staticmethod
    def _parse_standardized_sites(text: str) -> list[dict]:
        marker = "# CIF file created by FINDSYM"
        if marker not in text:
            return []
        lines = text.split(marker, 1)[1].splitlines()
        req = {"_atom_site_type_symbol", "_atom_site_symmetry_multiplicity", "_atom_site_wyckoff_symbol",
               "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z", "_atom_site_fract_symmform"}
        i = 0
        while i < len(lines):
            if lines[i].strip().lower() != "loop_":
                i += 1
                continue
            i += 1
            tags: list[str] = []
            while i < len(lines) and lines[i].strip().startswith("_"):
                tags.append(lines[i].strip().split(maxsplit=1)[0].lower())
                i += 1
            if not req.issubset(tags):
                continue
            tokens: list[str] = []
            while i < len(lines):
                s = lines[i].strip()
                if s.lower() == "loop_" or s.lower().startswith("data_") or s.startswith(("_", "#")):
                    break
                i += 1
                if s:
                    tokens.extend(shlex.split(s, comments=True, posix=True))
            w, idx, rows = len(tags), {t: k for k, t in enumerate(tags)}, []
            for start in range(0, len(tokens) - w + 1, w):
                row = tokens[start:start + w]
                try:
                    rows.append({
                        "atom_type": row[idx["_atom_site_type_symbol"]],
                        "_output_label": row[idx["_atom_site_label"]] if "_atom_site_label" in idx else "",
                        "multiplicity": int(row[idx["_atom_site_symmetry_multiplicity"]]),
                        "wyckoff_letter": row[idx["_atom_site_wyckoff_symbol"]],
                        "representative_frac_coords": [float(row[idx[f"_atom_site_fract_{ax}"]]) for ax in "xyz"],
                        "symmform_delta": row[idx["_atom_site_fract_symmform"]],
                        "parameters": {},
                    })
                except (KeyError, ValueError, IndexError):
                    continue
            return rows
        return []

    @staticmethod
    def _absolute_symmform(representative: list[float], delta_form: str, parameters: dict[str, float]) -> str:
        pieces = [p.strip() for p in delta_form.split(",")]
        if len(pieces) != 3:
            raise OutputParseError("findsym", f"invalid _atom_site_fract_symmform {delta_form!r}")
        out: list[str] = []
        for coord, delta in zip(representative, pieces, strict=True):
            if not re.search(r"D[xyz]", delta):
                out.append(FindsymWrapper._format_fraction(coord))
                continue
            expr = re.sub(r"D([xyz])", r"\1", delta)
            off = (float(coord) - FindsymWrapper._eval_symmform(expr, parameters)) % 1.0
            if np.isclose(off, 1.0, atol=1e-8) or np.isclose(off, 0.0, atol=1e-8):
                off = 0.0
            out.append(f"{expr}+{FindsymWrapper._format_fraction(off)}" if off else expr)
        return ",".join(out)

    @staticmethod
    def _eval_symmform(expression: str, parameters: dict[str, float]) -> float:
        try:
            tree = ast.parse(re.sub(r"(?<=\d)(?=[xyz])", "*", expression), mode="eval")
        except SyntaxError as exc:
            raise OutputParseError("findsym", f"invalid symmetry form expression {expression!r}") from exc

        def ev(node: ast.AST) -> float:
            if isinstance(node, ast.Expression):
                return ev(node.body)
            if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
                return float(node.value)
            if isinstance(node, ast.Name) and node.id in {"x", "y", "z"}:
                if node.id not in parameters:
                    raise OutputParseError("findsym", f"missing {node.id} parameter for symmetry form {expression!r}")
                return float(parameters[node.id])
            if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
                v = ev(node.operand)
                return v if isinstance(node.op, ast.UAdd) else -v
            if isinstance(node, ast.BinOp) and type(node.op) in _BIN_OPS:
                l, r = ev(node.left), ev(node.right)
                if isinstance(node.op, ast.Div) and r == 0.0:
                    raise OutputParseError("findsym", f"division by zero in symmetry form {expression!r}")
                return _BIN_OPS[type(node.op)](l, r)
            raise OutputParseError("findsym", f"unsupported symmetry form expression {expression!r}")

        return ev(tree)

    @staticmethod
    def _format_fraction(value: float) -> str:
        w = float(value) % 1.0
        if np.isclose(w, 1.0, atol=1e-8):
            w = 0.0
        f = Fraction(w).limit_denominator(48)
        if not np.isclose(float(f), w, atol=1e-8):
            return f"{w:.10g}"
        return str(f.numerator) if f.denominator == 1 else f"{f.numerator}/{f.denominator}"
