"""smodes 封装：参数 k 点上的位移模式（IR 活性 + 完整笛卡尔对称模）。"""

from __future__ import annotations

import copy
import re
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

import numpy as np
from pymatgen.core import Structure

from .base_wrapper import BaseWrapper

_NUM = r"([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)"
_KVEC_RE = re.compile(r"^k vector\s+(\S+)\s*=\s*\(([^)]*)\)", re.IGNORECASE)
_IRREP_RE = re.compile(r"^Irrep\s+(\S+)")
_DEG_RE = re.compile(r"^Degeneracy:\s+(\d+)", re.IGNORECASE)
_NMODES_RE = re.compile(r"^Total number of modes:\s+(\d+)", re.IGNORECASE)
_ATOM_POS_RE = re.compile(rf"^\s*(\d+)\s+(\S+)\s+{_NUM}\s+{_NUM}\s+{_NUM}\s*$")
_VEC_RE = re.compile(rf"^\s*{_NUM}\s+{_NUM}\s+{_NUM}\s*$")


@dataclass
class SmodesAtom:
    index: int
    species: str
    cart: np.ndarray


@dataclass
class SmodesModeBlock:
    irrep: str
    degeneracy: int
    k_label: str
    k_coords: tuple[str, ...]
    superlattice_cart: np.ndarray
    atoms: list[SmodesAtom]
    atom_indices: list[int]
    displacements_cart: np.ndarray
    active_k_coords: tuple[str, ...] | None = None
    request_parameters: tuple[str, ...] | None = None

    def dense_displacements(self) -> np.ndarray:
        out = np.zeros((len(self.atoms), 3), dtype=float)
        i2r = {a.index: i for i, a in enumerate(self.atoms)}
        if len(i2r) != len(self.atoms) or len(set(self.atom_indices)) != len(self.atom_indices):
            raise ValueError("Duplicate SMODES atom index")
        vectors = np.asarray(self.displacements_cart, dtype=float)
        if vectors.shape != (len(self.atom_indices), 3) or not np.isfinite(vectors).all():
            raise ValueError("Invalid SMODES displacement array")
        for idx, vec in zip(self.atom_indices, vectors, strict=True):
            if idx not in i2r:
                raise ValueError("Unknown SMODES atom index")
            out[i2r[idx]] = vec
        return out


class SmodesWrapper(BaseWrapper):
    """调用 smodes：IR 活性探测与完整对称模解析。"""

    def __init__(self) -> None:
        super().__init__()
        self.binary = str(Path(self.cfg.iso_bin).parent / "smodes")
        self._single_k_block_cache: dict[tuple, list[SmodesModeBlock]] = {}

    def active_irreps(
        self, structure: Structure, space_group_number: int, wyckoff_sites: list[dict],
        k_label: str, k_parameters: list[str] | None = None, species_filter: set[str] | None = None,
    ) -> set[str] | None:
        label = str(k_label).strip()
        params = tuple(str(v).strip() for v in (k_parameters or ()))
        return self.active_irreps_batch(
            structure, space_group_number, wyckoff_sites, [(label, list(params))], species_filter,
        )[(label, params)]

    def active_irreps_batch(
        self, structure: Structure, space_group_number: int, wyckoff_sites: list[dict],
        k_specs: list[tuple[str, list[str] | None]], species_filter: set[str] | None = None,
    ) -> dict[tuple[str, tuple[str, ...]], set[str] | None]:
        if not k_specs:
            return {}
        unique = list(dict.fromkeys((str(l).strip(), tuple(str(p).strip() for p in (ps or ()))) for l, ps in k_specs))
        labels = [l for l, _ in unique]
        if len(set(labels)) != len(labels):
            return {sp: self.active_irreps(structure, space_group_number, wyckoff_sites, sp[0], list(sp[1]) or None, species_filter=species_filter) for sp in unique}
        blocks = self.compute_mode_blocks(structure, space_group_number, wyckoff_sites, [(l, list(ps) or None) for l, ps in unique])
        if blocks is None:
            return {sp: None for sp in unique}
        by_lbl = {l: (l, ps) for l, ps in unique}
        res: dict[tuple[str, tuple[str, ...]], set[str] | None] = {sp: set() for sp in unique}
        for blk in blocks:
            sp = by_lbl.get(blk.k_label)
            if sp is None:
                continue
            if not species_filter:
                res[sp].add(blk.irrep)  # type: ignore[union-attr]
                continue
            for atom, vec in zip(blk.atoms, blk.dense_displacements(), strict=True):
                if np.max(np.abs(vec)) > 1e-8 and (m := re.match(r"([A-Z][a-z]?)", atom.species)) and m.group(1) in species_filter:
                    res[sp].add(blk.irrep)  # type: ignore[union-attr]
                    break
        return res

    def compute_mode_blocks(
        self, structure: Structure, space_group_number: int, wyckoff_sites: list[dict],
        k_specs: list[tuple[str, list[str] | None]],
    ) -> list[SmodesModeBlock] | None:
        if not k_specs:
            return []
        # The exact serialized structure includes Wyckoff assignments and
        # standard representatives, which can differ at identical geometry.
        basis = self._build_input(structure, space_group_number, wyckoff_sites, [])
        norm = [(str(label), tuple(str(v) for v in (params or ()))) for label, params in k_specs]
        cache = self._single_k_block_cache
        resolved = {key: cache[(basis, key)] for key in norm if (basis, key) in cache}
        missing = [key for key in dict.fromkeys(norm) if key not in resolved]
        if missing:
            requests = [(label, list(params) or None) for label, params in missing]
            try:
                stdout = self.run_stdin(self.binary, self._build_input(structure, space_group_number, wyckoff_sites, requests))
            except Exception:  # noqa: BLE001
                return None
            # Preserve zero-mode sections and repeated labels at different k.
            # Never shift a following section into an omitted request.
            lines = stdout.rstrip().splitlines()
            # A final sparse displacement column can be truncated even if
            # the declared degeneracy and the number of columns still agree.
            if not lines or lines[-1].strip() != "End of output":
                return None
            headers = [(i, m.group(1)) for i, line in enumerate(lines) if (m := _KVEC_RE.match(line.strip()))]
            if [label for _, label in headers] != [label for label, _ in missing]:
                return None
            starts = [i for i, _ in headers] + [len(lines)]
            for key, start, end in zip(missing, starts[:-1], starts[1:], strict=True):
                section = lines[start:end]
                counts = [int(m.group(1)) for line in section if (m := _NMODES_RE.match(line.strip()))]
                try:
                    parsed = parse_smodes_mode_blocks("\n".join(section))
                except ValueError:
                    return None
                if not counts or sum(counts) != sum(block.degeneracy for block in parsed):
                    return None
                for block in parsed:
                    block.request_parameters = key[1]
                resolved[key] = parsed
            for key in missing:
                if len(cache) >= 256:
                    cache.pop(next(iter(cache)))
                cache[(basis, key)] = resolved[key]
        return [copy.deepcopy(block) for key in norm for block in resolved[key]]

    @staticmethod
    def _build_input(
        structure: Structure, space_group_number: int, wyckoff_sites: list[dict],
        k_specs: list[tuple[str, list[str] | None]] | str, k_parameters: list[str] | None = None,
    ) -> str:
        if isinstance(k_specs, str):
            k_specs = [(k_specs, k_parameters)]
        lat = structure.lattice
        lines = [
            structure.composition.reduced_formula, str(space_group_number),
            f"{lat.a:.6f} {lat.b:.6f} {lat.c:.6f} {lat.alpha:.6f} {lat.beta:.6f} {lat.gamma:.6f}",
            str(len(wyckoff_sites)),
        ]
        for site in wyckoff_sites:
            std = site.get("standard_representative_frac_coords")
            frac = np.asarray(structure[site["representative_index"]].frac_coords if std is None else std, dtype=float)
            if std is not None and (frac.shape != (3,) or not np.all(np.isfinite(frac))):
                raise ValueError("standard Wyckoff representative must be a finite fractional 3-vector")
            cstr = " ".join(f"{x:.6f}".rstrip("0").rstrip(".") for x in frac)
            lines.append(f"{site['species']} {site['wyckoff_letter']}" + ("" if cstr.replace("0", "").replace(".", "").replace(" ", "") == "" else f" {cstr}"))
        lines.append(str(len(k_specs)))
        for kl, params in k_specs:
            lines.append(kl.strip() + (" " + " ".join(str(p).strip() for p in params) if params else ""))
        return "\n".join(lines) + "\n"

    @staticmethod
    def smodes_kparams(k_parameters: list[str] | None) -> list[str] | None:
        return [str(Fraction(str(p).strip())) for p in k_parameters] if k_parameters else None


def parse_smodes_mode_blocks(stdout: str) -> list[SmodesModeBlock]:
    blocks: list[SmodesModeBlock] = []
    k_label, k_coords, irrep, deg = "", (), "", 1
    superlat: list[list[float]] = []
    atoms: list[SmodesAtom] = []
    mode = ""
    c_idx: list[int] = []
    c_disp: list[list[float]] = []

    expected: int | None = None
    first_block = 0

    def _finish_irrep() -> None:
        nonlocal expected, first_block
        _flush()
        if irrep and (expected is None or expected != sum(b.degeneracy for b in blocks[first_block:])):
            raise ValueError(f"Incomplete SMODES irrep {irrep}")
        first_block, expected = len(blocks), None

    def _flush() -> None:
        nonlocal c_idx, c_disp
        if c_idx:
            if not irrep or not atoms or deg < 1 or not all(np.isfinite(a.cart).all() for a in atoms):
                raise ValueError("Incomplete SMODES mode header or atom table")
            lat = np.asarray(superlat, dtype=float)
            if lat.shape != (3, 3) or not np.isfinite(lat).all() or np.linalg.matrix_rank(lat) < 3:
                raise ValueError("Missing or singular SMODES superlattice")
            block = SmodesModeBlock(irrep, deg, k_label, k_coords, lat, list(atoms), list(c_idx), np.asarray(c_disp, dtype=float))
            block.dense_displacements()
            blocks.append(block)
        c_idx, c_disp = [], []

    for raw in stdout.splitlines():
        line, s = raw.rstrip(), raw.strip()
        if m := _KVEC_RE.match(s):
            _finish_irrep()
            k_label, k_coords, irrep, atoms, superlat, mode = m.group(1), tuple(p.strip() for p in m.group(2).split(",")), "", [], [], ""
        elif m := _IRREP_RE.match(s):
            _finish_irrep()
            irrep, deg, superlat, atoms, mode = m.group(1), 1, [], [], ""
        elif m := _DEG_RE.match(s):
            deg = int(m.group(1))
        elif m := _NMODES_RE.match(s):
            if expected is not None:
                raise ValueError("Duplicate SMODES mode count")
            expected = int(m.group(1))
        elif s.lower().startswith("vectors defining superlattice"):
            superlat, mode = [], "lat"
        elif s.lower().startswith("atom") and "position" in s.lower():
            atoms, mode = [], "atoms"
        elif "Symmetry modes:" in s:
            mode = "modes"
        elif mode == "lat":
            if m := _VEC_RE.match(s):
                superlat.append([float(m.group(i)) for i in range(1, 4)])
                if len(superlat) >= 3:
                    mode = ""
            elif s:
                mode = ""
        elif mode == "atoms":
            if m := _ATOM_POS_RE.match(line):
                atoms.append(SmodesAtom(int(m.group(1)), m.group(2), np.array([float(m.group(i)) for i in range(3, 6)], dtype=float)))
            elif s and s[0].isdigit():
                raise ValueError("Invalid SMODES numeric atom row")
            elif s.startswith(("*", "Irrep")):
                mode = ""
        elif mode == "modes":
            if s.startswith("---"):
                _flush()
            elif ("displacement" in s and "atom" in s) or s.lower().startswith("the following include"):
                continue
            elif m := _ATOM_POS_RE.match(line):
                if not any(a.index == int(m.group(1)) and a.species == m.group(2) for a in atoms):
                    raise ValueError("Inconsistent SMODES atom identity")
                c_idx.append(int(m.group(1)))
                c_disp.append([float(m.group(i)) for i in range(3, 6)])
            elif s and s[0].isdigit():
                raise ValueError("Invalid SMODES numeric atom row")
            elif s.startswith(("*", "Irrep")):
                _flush()
                mode = ""
    _finish_irrep()
    return blocks
