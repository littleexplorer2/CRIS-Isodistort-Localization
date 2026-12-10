"""smodes 封装：参数 k 点上的位移模式（IR 活性 + 完整笛卡尔对称模）。"""

from __future__ import annotations

import copy
import re
from dataclasses import dataclass, field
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
class SmodesIrrepActivity:
    label: str
    species: set[str] = field(default_factory=set)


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

    def dense_displacements(self) -> np.ndarray:
        out = np.zeros((len(self.atoms), 3), dtype=float)
        i2r = {a.index: i for i, a in enumerate(self.atoms)}
        for idx, vec in zip(self.atom_indices, self.displacements_cart, strict=False):
            if (row := i2r.get(idx)) is not None:
                out[row] = vec
        return out


class SmodesWrapper(BaseWrapper):
    """调用 smodes：IR 活性探测与完整对称模解析。"""

    def __init__(self) -> None:
        super().__init__()
        self.binary = str(Path(self.cfg.iso_bin).parent / "smodes")
        self._mode_block_cache: dict[tuple, list[SmodesModeBlock]] = {}

    def active_irreps(
        self, structure: Structure, space_group_number: int, wyckoff_sites: list[dict],
        k_label: str, k_parameters: list[str] | None = None, species_filter: set[str] | None = None,
    ) -> set[str] | None:
        try:
            stdout = self.run_stdin(self.binary, self._build_input(structure, space_group_number, wyckoff_sites, [(k_label, k_parameters)]))
        except Exception:  # noqa: BLE001
            return None
        acts = self._parse_irrep_activities(stdout)
        return {a.label for a in acts} if not species_filter else {a.label for a in acts if a.species & species_filter}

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
            for atom, vec in zip(blk.atoms, blk.dense_displacements(), strict=False):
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
        skey = (
            tuple(round(float(v), 8) for v in structure.lattice.matrix.ravel()),
            tuple(s.species_string for s in structure),
            tuple(round(float(v), 8) for v in np.asarray(structure.frac_coords, dtype=float).ravel()),
        )
        norm = [(str(sp[0]), tuple(str(v) for v in (sp[1] or ()))) for sp in k_specs]
        scache = getattr(self, "_single_k_block_cache", None)
        if scache is None:
            scache = self._single_k_block_cache = {}
        bkey = (int(space_group_number), skey)
        miss_raw, miss_norm, seen = [], [], set()
        for raw, ns in zip(k_specs, norm, strict=True):
            if (bkey, ns) not in scache and ns not in seen:
                seen.add(ns)
                miss_raw.append(raw)
                miss_norm.append(ns)
        if miss_raw:
            try:
                stdout = self.run_stdin(self.binary, self._build_input(structure, space_group_number, wyckoff_sites, miss_raw))
            except Exception:  # noqa: BLE001
                return None
            parsed = parse_smodes_mode_blocks(stdout)
            if len(miss_norm) == 1:
                scache[(bkey, miss_norm[0])] = parsed
            else:
                buckets: dict[tuple[str, tuple[str, ...]], list[SmodesModeBlock]] = {ns: [] for ns in miss_norm}
                by_lbl: dict[str, list[tuple[str, tuple[str, ...]]]] = {}
                for ns in miss_norm:
                    by_lbl.setdefault(ns[0], []).append(ns)
                cursor: dict[str, int] = {}
                last_kc: dict[str, tuple[str, ...]] = {}
                for blk in parsed:
                    choices = by_lbl.get(blk.k_label)
                    if not choices:
                        continue
                    if len(choices) == 1:
                        buckets[choices[0]].append(blk)
                    else:
                        ci = cursor.get(blk.k_label, 0)
                        if blk.k_label in last_kc and blk.k_coords != last_kc[blk.k_label]:
                            ci = min(ci + 1, len(choices) - 1)
                        cursor[blk.k_label], last_kc[blk.k_label] = ci, blk.k_coords
                        buckets[choices[ci]].append(blk)
                for ns, blks in buckets.items():
                    if len(scache) >= 256:
                        scache.pop(next(iter(scache)))
                    scache[(bkey, ns)] = blks
        return [copy.copy(blk) for ns in norm for blk in scache.get((bkey, ns), ())]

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
    def _parse_irrep_activities(stdout: str) -> list[SmodesIrrepActivity]:
        by_lbl: dict[str, SmodesIrrepActivity] = {}
        for blk in parse_smodes_mode_blocks(stdout):
            act = by_lbl.setdefault(blk.irrep, SmodesIrrepActivity(label=blk.irrep))
            for atom, vec in zip(blk.atoms, blk.dense_displacements(), strict=False):
                if np.max(np.abs(vec)) > 1e-8 and (m := re.match(r"([A-Z][a-z]?)", atom.species)):
                    act.species.add(m.group(1))
        return list(by_lbl.values())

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

    def _flush() -> None:
        nonlocal c_idx, c_disp
        if c_idx and irrep and atoms:
            lat = np.asarray(superlat, dtype=float) if len(superlat) == 3 else np.eye(3)
            blocks.append(SmodesModeBlock(irrep, deg, k_label, k_coords, lat, list(atoms), list(c_idx), np.asarray(c_disp, dtype=float)))
        c_idx, c_disp = [], []

    for raw in stdout.splitlines():
        line, s = raw.rstrip(), raw.strip()
        if m := _KVEC_RE.match(s):
            _flush()
            k_label, k_coords, irrep, atoms, superlat, mode = m.group(1), tuple(p.strip() for p in m.group(2).split(",")), "", [], [], ""
        elif m := _IRREP_RE.match(s):
            _flush()
            irrep, deg, superlat, atoms, mode = m.group(1), 1, [], [], ""
        elif m := _DEG_RE.match(s):
            deg = int(m.group(1))
        elif _NMODES_RE.match(s):
            continue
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
            elif s.startswith(("*", "Irrep")):
                mode = ""
        elif mode == "modes":
            if s.startswith("---"):
                _flush()
            elif ("displacement" in s and "atom" in s) or s.lower().startswith("the following include"):
                continue
            elif m := _ATOM_POS_RE.match(line):
                c_idx.append(int(m.group(1)))
                c_disp.append([float(m.group(i)) for i in range(3, 6)])
            elif s.startswith(("*", "Irrep")):
                _flush()
                mode = ""
    _flush()
    return blocks
