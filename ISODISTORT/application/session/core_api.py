"""Core Python API: end-to-end ISODISTORT session (Search Page -> Distortion Page -> Export)."""
from __future__ import annotations

import copy
import hashlib
import json
import re
import threading
import time
from collections.abc import Callable, Mapping
from dataclasses import asdict, replace
from fractions import Fraction
from pathlib import Path

import numpy as np
import spglib
from pymatgen.core import DummySpecies, Lattice, Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from backend.export import (
    DisplaciveExportData,
    DisplaciveSubgroupIdentity,
    ExactParentChildEmbedding,
    ParentChildSiteMapping,
    ParentOrbitType,
    StrainExportData,
    StructureExporter,
    SubgroupExportSpec,
    build_export_zip,
    exact_child_operations,
    method3_case_folder,
    parse_export_formats,
    parse_export_method,
    unique_folder_name,
)
from backend.export.cif_displacive_model import (
    ChildAtom,
    ExactChildFrame,
    ExactSeitzOperation,
    ModeScaleProvenance,
    RawModeColumn,
    build_displacive_cif_model,
)
from backend.input_cif import (
    SymmetryValidator,
    build_supercell,
    child_origin_translation,
    read_cif,
    read_structure,
)
from backend.messages import t
from backend.method1 import DomainGenerator, Method1Query, Method1ResultItem, Method1Solver
from backend.method2 import (
    DistortionMapper,
    Method2Query,
    Method2Solver,
    validate_single_irrep_count,
    verify_mapped_microscopic_columns,
)
from backend.method3 import (
    FiniteGroup,
    Method3Query,
    Method3Solver,
    distinct_method3_products,
    RationalRepresentation,
    analyze_fixed_space,
    symmetric_square_representation,
)
from backend.method4 import (
    DistortionEngine,
    Method4Query,
    ModeDecomposer,
    apply_canonical_strain_basis,
    canonical_strain_definitions_from_iso,
    compute_homogeneous_strain_modes,
)
from backend.models.phase_path import (
    DEFAULT_DISTORTION_TYPES,
    DISTORTION_TYPES,
    PhasePath,
    normalize_distortion_types,
    require_supported_physical_types,
    validate_modulation_count,
)
from backend.tables.kpoints_official import (
    KPOINT_OFFICIAL,
    official_kparams_to_iso,
    official_special_k_coords,
)
from backend.tables.spacegroup_meta import crystal_system_for_number
from backend.utils import IsodistortError, get_config
from backend.utils.affine_embeddings import embedding_from_identity, parent_affine_group
from backend.utils.lattice import (
    as_fraction,
    canonical_orbit_hnf,
    centering_multiplicity,
    centering_primitive_matrix,
    determinant,
    identity_matrix,
    inverse,
    is_integral,
    multiply,
    rational_matrix,
    reduce_monoclinic_triclinic_basis,
    same_lattice_in_point_group_orbit,
)
from backend.utils.opd_format import _centering_letter
from backend.utils.parent_header import parent_wyckoff_display
from backend.utils.schoenflies import hm_symbol, schoenflies_symbol
from backend.utils.text_parser import parse_basis_token, parse_fraction
from backend.wrappers import (
    DistortionMode,
    FindsymSettingMismatchError,
    FindsymWrapper,
    IsoWrapper,
    SubgroupInfo,
)
from backend.wrappers.isotropy_cache import (
    IsotropyCacheEntry,
    delete_isotropy_cache,
    list_isotropy_cache,
)
from backend.wrappers.smodes_wrapper import SmodesWrapper

from .contracts import (
    DisplacementColumn,
    DisplacementSnapshot,
    ExportBatchPlan,
    ExportCandidateFailure,
    ExportCancelledError,
    ExportPreparationError,
    ModeIdentityFailure,
    UnresolvedModeIdentityError,
)
from .publication import (
    _export_failure_report_payloads,
    _published_export_folder_names,
    publish_export_batch,
    render_export_batch,
)


class IsoDistort:
    """ISODISTORT primary session entry point (load -> search -> modes -> distort -> export)."""

    _RUNTIME_FIELDS = frozenset({
        "cfg", "_iso", "_findsym", "_sym_val", "_dist_mapper", "_dist_engine",
        "_domain_gen", "_method1", "_method2", "_method3", "_exporter", "_smodes", "_special_subgroups_lock",
    })

    def __init__(self) -> None:
        self._iso = self._findsym = self._smodes = None
        try:
            self.cfg = get_config()
            self._iso = IsoWrapper()
            self._findsym: FindsymWrapper | None = None
            self._sym_val = SymmetryValidator()
            self._dist_mapper = DistortionMapper()
            self._dist_engine = DistortionEngine(self._dist_mapper)
            self._domain_gen = DomainGenerator(self._iso)
            self._method1 = Method1Solver(self._iso)
            self._method2 = Method2Solver(self._iso)
            self._method3 = Method3Solver(self._iso)
            self._exporter = StructureExporter()
            self._smodes = SmodesWrapper()
            self._special_subgroups_lock = threading.Lock()

            self.structure: Structure | None = None
            self.symmetry_info: dict | None = None
            self.structure_path: Path | None = None
            self.number_of_independent_modulations: int = 0
            self.distortion_scope: dict[str, list[str]] = {}
            self.distortion_types: list[str] = DEFAULT_DISTORTION_TYPES.copy()
            self._reset_derived_state()
        except BaseException as exc:
            try:
                self.close()
            except Exception as cleanup_error:
                raise exc from cleanup_error
            raise

    def snapshot_for_action(self) -> IsoDistort:
        state = copy.deepcopy({k: v for k, v in vars(self).items() if k not in self._RUNTIME_FIELDS})
        worker = type(self)()
        try:
            for name in ("_iso", "_smodes", "_findsym"):
                source = getattr(self, name)
                if source is None:
                    continue
                target = getattr(worker, name)
                if target is None:
                    target = FindsymWrapper()
                    setattr(worker, name, target)
                target.clone_runtime_from(source)
            worker.__dict__.update(state)
        except BaseException as exc:
            try:
                worker.close()
            except Exception as cleanup_error:
                raise exc from cleanup_error
            raise
        return worker

    def snapshot_for_export(self) -> IsoDistort:
        if self.structure is None or self.symmetry_info is None:
            raise RuntimeError("parent structure is not loaded")
        return self.snapshot_for_action()

    def close(self) -> None:
        failures = []
        for name in ("_iso", "_findsym", "_smodes"):
            if (w := getattr(self, name, None)) is not None:
                try:
                    w.close()
                except Exception as exc:
                    failures.append(exc)
        if failures:
            raise RuntimeError("Could not close all session wrappers: " + "; ".join(f"{type(e).__name__}: {e}" for e in failures)) from failures[0]

    # ---- Stage 1: Structure input & symmetry ----

    def load_structure(self, cif_path: str | Path) -> Structure:
        path = Path(cif_path)
        structure = read_cif(path) if path.suffix.lower() == ".cif" else read_structure(path)
        self._install_parent_structure(structure, path.resolve())
        print(t("load.done", sg=self.symmetry_info["space_group_number"], sym=self.symmetry_info["space_group_symbol"], n=len(self.structure)))
        return self.structure

    def set_structure(self, structure: Structure) -> Structure:
        self._install_parent_structure(structure, None)
        return self.structure

    def _install_parent_structure(self, structure: Structure, source_path: Path | None) -> None:
        symmetry_info = self._sym_val.validate(structure)
        previous = (self.structure, self.structure_path, self.symmetry_info, self._findsym)
        try:
            self.structure, self.structure_path, self.symmetry_info = structure, source_path, symmetry_info
            if source_path is not None:
                self.parent_wyckoff_display()
            self._attach_standard_parent_orbits()
            if source_path is not None:
                self.parent_wyckoff_display()
        except Exception:
            self.structure, self.structure_path, self.symmetry_info, self._findsym = previous
            raise
        self._reset_derived_state()

    def parent_wyckoff_display(self) -> list[str]:
        if self.structure is None or not self.symmetry_info:
            return []
        return parent_wyckoff_display(self.structure, self.symmetry_info.get("wyckoff_sites") or [], self.structure_path)

    def _canonicalize_parent_setting(self) -> None:
        if self.structure is None or not self.symmetry_info:
            raise RuntimeError("parent structure is not loaded")
        orig = self.structure
        orig_sites = list(self.symmetry_info.get("wyckoff_sites") or [])
        if not orig_sites:
            raise IsodistortError("cannot standardize a parent without Wyckoff orbits")

        atom_tokens: list[DummySpecies | None] = [None] * len(orig)
        tok_site: dict[str, dict] = {}
        tok_species: dict[str, object] = {}
        for idx, site in enumerate(orig_sites):
            tok = DummySpecies(f"X{idx}")
            tname = str(tok)
            tok_site[tname] = site
            tok_species[tname] = orig[int(site["representative_index"])].species
            for ai in site.get("equivalent_indices") or []:
                atom_tokens[int(ai)] = tok
        if any(tok is None for tok in atom_tokens):
            raise IsodistortError("cannot standardize parent: physical orbits do not cover every atom")

        tagged = Structure(orig.lattice, atom_tokens, orig.frac_coords, coords_are_cartesian=False)
        sga = SpacegroupAnalyzer(tagged, symprec=self._sym_val.symprec_angstrom, angle_tolerance=self._sym_val.angle_tolerance_degrees)
        exp_sg = int(self.symmetry_info["space_group_number"])
        if int(sga.get_space_group_number()) != exp_sg:
            raise IsodistortError("orbit-preserving parent standardization changed the space group")
        t_std = sga.get_conventional_standard_structure(international_monoclinic=False)
        std_toks = [s.species_string for s in t_std]
        try:
            std_sp = [tok_species[tk] for tk in std_toks]
        except KeyError as exc:
            raise IsodistortError(f"parent standardization returned an unknown orbit token {exc.args[0]!r}") from exc
        std_struct = Structure(t_std.lattice, std_sp, t_std.frac_coords, coords_are_cartesian=False)
        std_info = self._sym_val.validate(std_struct)
        if int(std_info["space_group_number"]) != exp_sg:
            raise IsodistortError("standardized parent no longer has the detected space group")

        for s_site in std_info.get("wyckoff_sites") or []:
            toks = {std_toks[int(i)] for i in s_site.get("equivalent_indices") or []}
            if len(toks) != 1:
                raise IsodistortError("standardized physical orbit combines distinct source orbits")
            src = tok_site[next(iter(toks))]
            if int(src["multiplicity"]) * len(std_struct) != int(s_site["multiplicity"]) * len(orig):
                raise IsodistortError("standardized physical orbit has an inconsistent cell-index scaling")
            for f in ("display_label", "display_order"):
                if f in src:
                    s_site[f] = src[f]
        self.structure, self.symmetry_info = std_struct, std_info

    def _attach_standard_parent_orbits(self) -> None:
        if self.structure is None or not self.symmetry_info:
            return
        sites = self.symmetry_info.get("wyckoff_sites") or []
        if self._findsym is None:
            self._findsym = FindsymWrapper()
        setting_change = None
        try:
            meta = self._findsym.standardize_wyckoff_orbits(self.structure, sites, expected_space_group=int(self.symmetry_info["space_group_number"]))
        except FindsymSettingMismatchError as exc:
            setting_change = exc.result
            try:
                self._canonicalize_parent_setting()
                sites = self.symmetry_info.get("wyckoff_sites") or []
                meta = self._findsym.standardize_wyckoff_orbits(self.structure, sites, expected_space_group=int(self.symmetry_info["space_group_number"]))
            except (IsodistortError, OSError, ValueError) as conv_exc:
                raise IsodistortError(f"FINDSYM requires a parent-setting conversion, but the complete structure could not be standardized: {conv_exc}") from conv_exc
        except (IsodistortError, OSError) as exc:
            self.symmetry_info["parent_orbit_standardization"] = {"status": "unavailable", "source": "findsym", "reason": str(exc)}
            return
        for site, std in zip(sites, meta, strict=True):
            site.update(std)
        std_rec: dict = {"status": "canonicalized" if setting_change is not None else "available", "source": "findsym"}
        if setting_change is not None:
            std_rec["input_basis_vectors"] = [list(v) for v in setting_change.basis_vectors]
            std_rec["input_origin"] = list(setting_change.origin)
        self.symmetry_info["parent_orbit_standardization"] = std_rec

    def _require_verified_parent_setting(self) -> None:
        std = (getattr(self, "symmetry_info", None) or {}).get("parent_orbit_standardization")
        if not isinstance(std, dict) or std.get("status") != "unavailable":
            return
        reason = str(std.get("reason") or "FINDSYM standardization unavailable")
        raise IsodistortError(
            "Parent setting has not been verified against the ISO standard frame. "
            "Repair the FINDSYM runtime and reload the parent structure before "
            f"running searches, calculating modes or exporting subgroups. Details: {reason}"
        )

    def _reset_derived_state(self) -> None:
        self.subgroups: list[SubgroupInfo] = []
        self._unresolved_method3_embedding_keys: set[tuple] = set()
        self.clear_selected_modes()
        self._special_subgroups_cache: list | None = None
        self._conv_to_prim_cache: np.ndarray | None = None
        self._parent_rotations_cache: list[np.ndarray] | None = None
        self._strain_representation_cache = None
        self._lattice_standardization_cache: dict[tuple, tuple[np.ndarray, np.ndarray]] = {}

    def set_subgroup_candidates(self, subgroups: list[SubgroupInfo]) -> None:
        self.subgroups = list(subgroups)

    def clear_selected_modes(self) -> None:
        self._selected_subgroup: SubgroupInfo | None = None
        self.phase_path: PhasePath | None = None
        self.distortion_modes: list[DistortionMode] = []
        self.mode_displacements: dict = {}
        self.mode_occupancies: dict = {}
        self.mode_displacements_sc: dict = {}
        self._mode_label_overrides: dict[str, str] = {}
        self.distorted_structure: Structure | None = None
        self._mode_cache_key: tuple | None = None
        self._generated_structure_cache_key: tuple | None = None

    def list_isotropy_cache(self) -> list[IsotropyCacheEntry]:
        return list_isotropy_cache(self._iso)

    def delete_isotropy_cache(self, names: list[str]) -> dict:
        return delete_isotropy_cache(self._iso, names)

    @staticmethod
    def _method3_embedding_guard_key(subgroup: SubgroupInfo) -> tuple:
        emb_id = str(getattr(subgroup, "method3_embedding_id", "") or "").strip()
        ctx = "exact_fixed_space" if str(getattr(subgroup, "method3_route_resolution", "")) == "exact_fixed_space" else "single_irrep"

        def _sc(v) -> tuple:
            try:
                f = as_fraction(v)
                return ("fraction", f.numerator, f.denominator)
            except (TypeError, ValueError):
                return ("symbol", str(v))

        basis = rational_matrix(subgroup.basis_vectors or identity_matrix())
        prim = multiply(centering_primitive_matrix(_centering_letter(int(subgroup.space_group_number))), basis)
        pinv = inverse(prim)
        orig = tuple(as_fraction(v) for v in (subgroup.origin or (0, 0, 0)))
        coeffs = tuple(sum(orig[r] * pinv[r][c] for r in range(3)) for c in range(3))
        red = tuple(v - (v.numerator // v.denominator) for v in coeffs)
        canon_orig = tuple(sum(red[r] * prim[r][c] for r in range(3)) for c in range(3))

        return (
            "exact-route-identity-v3", emb_id or None, ctx,
            int(subgroup.parent_sg), int(subgroup.space_group_number), int(subgroup.subgroup_index), int(subgroup.size),
            str(subgroup.space_group_symbol or ""), str(subgroup.k_point_label or ""),
            tuple(_sc(v) for v in (subgroup.k_coordinates or [])),
            str(subgroup.irrep_label or ""), str(subgroup.opd_symbol or ""), str(subgroup.opd_dir_raw or ""),
            tuple(_sc(v) for v in (subgroup.opd_vector or [])),
            tuple(_sc(v) for v in (subgroup.k_parameters or [])),
            str(getattr(subgroup, "k_active_raw", "") or "").strip(),
            tuple(tuple(_sc(v) for v in r) for r in (subgroup.basis_vectors or [])),
            tuple(_sc(v) for v in canon_orig),
        )

    def _require_resolved_route(self, subgroup: SubgroupInfo) -> None:
        if (getattr(subgroup, "method3_route_resolution", "") == "affine_only_unresolved_coupled_route"
                or self._method3_embedding_guard_key(subgroup) in getattr(self, "_unresolved_method3_embedding_keys", set())):
            raise RuntimeError("This affine embedding has no resolved single-IR or coupled-IR second-stage route")

    @staticmethod
    def _copy_distortion_scope(scope: dict | None) -> dict[str, list[str]]:
        return {str(k): ([v] if isinstance(v, str) else [str(x) for x in (v or [])]) for k, v in (scope or {}).items()}

    @staticmethod
    def _canonical_distortion_types(distortion_types) -> tuple[str, ...]:
        sel = set(normalize_distortion_types(distortion_types))
        return tuple(tp for tp in DISTORTION_TYPES if tp in sel)

    def _mode_context_key(self, subgroup: SubgroupInfo, nmod: int, distortion_types, distortion_scope: dict | None = None) -> tuple:
        types = self._canonical_distortion_types(distortion_types)
        scope = self._copy_distortion_scope(getattr(self, "distortion_scope", {}) if distortion_scope is None else distortion_scope)
        res_scope = tuple((tp, tuple(sorted(self._scope_species(tp, scope=scope)))) for tp in types if tp != "strain")
        return ("distortion-mode-context-v1", self._method3_embedding_guard_key(subgroup), int(nmod), types, res_scope)

    def _mark_generated_structure_context(self) -> None:
        self._generated_structure_cache_key = getattr(self, "_mode_cache_key", None)

    # ---- Distortion scope & types ----

    def species(self) -> list[str]:
        return [] if getattr(self, "structure", None) is None else sorted({s.species_string for s in self.structure})

    def set_distortion_scope(self, scope: Mapping | None) -> None:
        if scope is None:
            self.distortion_scope = {}
            return
        if not isinstance(scope, Mapping):
            raise ValueError("scope must be a mapping of distortion types to species")
        parsed, valid = {}, set(DISTORTION_TYPES)
        for tp, val in scope.items():
            if tp not in valid:
                raise ValueError(f"unsupported scope distortion type: {tp}")
            if val is None:
                continue
            if isinstance(val, str) and val.strip().lower() in ("*", "all", "全部"):
                parsed[tp] = ["*"]
            elif isinstance(val, (list, tuple)) and all(isinstance(sp, str) and sp for sp in val):
                parsed[tp] = ["*"] if "*" in val else list(val)
            else:
                raise ValueError(f"scope.{tp} must be a list or tuple of species, '*' or None")
        self.distortion_scope = parsed

    def set_distortion_types(self, distortion_types) -> None:
        selected = normalize_distortion_types(distortion_types)
        for tp in selected:
            if tp != "strain":
                self._scope_species(tp)
        self.distortion_types = selected

    def _iso_kpoint_raw(self, k_point_label: str):
        label = k_point_label.strip()
        return next((kp for kp in self._iso.list_k_points(self.symmetry_info["space_group_number"]) if kp.label == label), None)

    def _resolve_iso_kparams(self, k_point_label: str, k_parameters: list | None) -> list | None:
        if not k_parameters:
            return None
        iso_kp = self._iso_kpoint_raw(k_point_label)
        if iso_kp is None:
            return list(k_parameters)
        return official_kparams_to_iso(self.symmetry_info["space_group_number"], k_point_label, k_parameters, iso_kp)

    def _is_parametric_kpoint(self, k_point_label: str) -> bool:
        iso_kp = self._iso_kpoint_raw(k_point_label)
        return bool(iso_kp and iso_kp.parameters)

    def _displacive_activity(self, label: str, params: list | None, species: set[str]) -> set[str]:
        if not species:
            return set()
        active = self._smodes.active_irreps(
            self.structure, self.symmetry_info["space_group_number"], self.symmetry_info["wyckoff_sites"],
            label, params, species_filter=species,
        ) if label else None
        if active is None:
            raise RuntimeError(f"Could not establish displacive irrep activity from smodes for k point: {label}")
        return active

    def _filter_subgroups_for_search(self, subgroups: list[SubgroupInfo], k_point_label: str, official_kparams: list | None) -> list[SubgroupInfo]:
        types = normalize_distortion_types(self.distortion_types)
        require_supported_physical_types(types)
        want_disp, want_strain = "displacive" in types, "strain" in types
        if not subgroups:
            return subgroups
        active_disp: set[str] = set()
        if want_disp:
            iso_p = self._resolve_iso_kparams(k_point_label, official_kparams) if self._is_parametric_kpoint(k_point_label) else None
            active_disp = self._displacive_activity(k_point_label, iso_p, self._union_scope_species(types))
        parent_sg = int((self.symmetry_info or {}).get("space_group_number") or 0)
        kept = []
        for sg in subgroups:
            ir = (sg.irrep_label or "").strip()
            if ir.startswith("m"):
                continue
            ok = ir in active_disp
            if not ok and want_strain:
                ok = self._keep_strain_only_irrep(sg, parent_sg)
            if ok:
                kept.append(sg)
        return kept

    def _tag_official_kparams(self, subgroups: list[SubgroupInfo], official_kparams: list | None) -> None:
        if not official_kparams:
            return
        tagged = list(official_kparams)
        for sg in subgroups:
            sg.k_parameters = list(tagged)
            if coords := official_special_k_coords(int(sg.parent_sg or 0), sg.k_point_label or "", sg.k_coordinates or [], tagged):
                if sg.k_coordinates and coords != sg.k_coordinates:
                    raise ValueError("Coordinate convention change would alter the selected ISO k vector")
                sg.k_coordinates = coords
            # Keep the source arm order already resolved in the ISO coordinate frame.

    def _scope_species(self, type_name: str, *, scope: dict | None = None) -> set[str]:
        all_sp = set(self.species())
        val = (self.distortion_scope if scope is None else scope).get(type_name)
        if val is None or "*" in val or (type_name == "strain" and not val):
            return all_sp
        selected = set(val)
        if getattr(self, "structure", None) is not None:
            selected.intersection_update(all_sp)
        if not selected and type_name != "strain":
            raise ValueError(f"{type_name} scope is empty; select species or disable the type")
        return selected

    def _letters_for_species(self, species_set) -> list[str]:
        if not self.symmetry_info:
            return []
        return list(dict.fromkeys(s["wyckoff_letter"] for s in self.symmetry_info["wyckoff_sites"] if s["species"] in species_set))

    def _orbit_ids_for_species(self, species_set) -> list[str]:
        if not self.symmetry_info:
            return []
        return list(dict.fromkeys(oid for s in self.symmetry_info["wyckoff_sites"] if s["species"] in species_set and (oid := str(s.get("orbit_id") or ""))))

    # ---- Method 1 options & canonicalization ----

    def space_group_preferences(self) -> str:
        return "monoclinic axes a(b)c, monoclinic cell choice 1, orthorhombic axes abc, origin choice 2, hexagonal axes, SSG standard setting"

    def _canonicalize_subgroup_cells(self, subgroups: list) -> None:
        """Reduce the child cell within the allowed Hall-setting class."""
        lat = getattr(getattr(self, "structure", None), "lattice", None)
        if lat is None:
            return
        parent_lat = np.asarray(lat.matrix, dtype=float)
        for sg in subgroups:
            sg_num, basis = int(getattr(sg, "space_group_number", 0) or 0), getattr(sg, "basis_vectors", None)
            if 1 <= sg_num <= 15 and basis and (red := reduce_monoclinic_triclinic_basis(sg_num, basis, parent_lat)):
                sg.basis_vectors = [[float(v) for v in row] for row in red[0]]
                sg.basis_raw = red[1]

    def _ensure_special_subgroups(self) -> list:
        if self.structure is None:
            raise RuntimeError(t("err.load_first"))
        self._require_verified_parent_setting()
        with self._special_subgroups_lock:
            if self._special_subgroups_cache is None:
                subs = self._iso.enumerate_all_special_subgroups(self.symmetry_info["space_group_number"])
                self._canonicalize_subgroup_cells(subs)
                self._special_subgroups_cache = subs
        return self._special_subgroups_cache

    def _filter_method1_by_types(self, items, distortion_types) -> list:
        types = normalize_distortion_types(distortion_types or self.distortion_types)
        require_supported_physical_types(types)
        want_disp, want_strain = "displacive" in types, "strain" in types
        if not items:
            return items
        active_by_k: dict[str, set[str] | None] = {}
        if want_disp and self.structure is not None and self.symmetry_info:
            sp = self._union_scope_species(types) or None
            k_labels = sorted({it.subgroup.k_point_label for it in items if it.subgroup.k_point_label})
            sg_n, wy = self.symmetry_info["space_group_number"], self.symmetry_info["wyckoff_sites"]
            if hasattr(self._smodes, "active_irreps_batch"):
                batch = self._smodes.active_irreps_batch(self.structure, sg_n, wy, [(kp, None) for kp in k_labels], species_filter=sp)
                for kp in k_labels:
                    active_by_k[kp] = batch.get((kp, ()))
            else:
                for kp in k_labels:
                    active_by_k[kp] = self._smodes.active_irreps(self.structure, sg_n, wy, kp, None, species_filter=sp)
            if any(not it.subgroup.k_point_label for it in items):
                active_by_k[""] = None
        if want_disp and (unres := sorted(lb for lb, a in active_by_k.items() if a is None)):
            raise RuntimeError("Could not establish displacive irrep activity from smodes for k point(s): " + ", ".join(unres))

        p_sg = int(self.symmetry_info["space_group_number"]) if self.symmetry_info else 0
        kept = []
        for item in items:
            ir = (item.subgroup.irrep_label or "").strip()
            if ir.startswith("m"):
                continue
            ok = (active_by_k.get(item.subgroup.k_point_label) is not None and ir in active_by_k[item.subgroup.k_point_label]) if want_disp else False  # type: ignore[operator]
            if (want_strain and self._keep_strain_only_irrep(item, p_sg)) or ok:
                kept.append(item)
        return kept

    def _filter_method3_routes_by_types(self, items, distortion_types) -> list:
        types = normalize_distortion_types(distortion_types or self.distortion_types)
        require_supported_physical_types(types)
        want_disp, want_strain = "displacive" in types, "strain" in types
        if not items:
            return items
        routes = [r for it in items for r in (it.routes if it.routes is not None else [it.subgroup])]
        active_by_k: dict[tuple[str, tuple[str, ...]], set[str]] = {}
        if want_disp and self.structure is not None and self.symmetry_info:
            sp = self._scope_species("displacive")
            for route in routes:
                kl, kp = str(route.k_point_label or ""), tuple(str(v) for v in (route.k_parameters or []))
                if (kl, kp) in active_by_k:
                    continue
                active_by_k[(kl, kp)] = self._displacive_activity(kl, self._resolve_iso_kparams(kl, list(kp)) if kp else None, sp)

        p_sg = int((self.symmetry_info or {}).get("space_group_number") or 0)

        def _route_active(route: SubgroupInfo) -> bool:
            ir = str(route.irrep_label or "").strip()
            if ir.startswith("m"):
                return False
            if want_disp:
                act = active_by_k.get((str(route.k_point_label or ""), tuple(str(v) for v in (route.k_parameters or []))))
                if act is not None and ir in act:
                    return True
            if want_strain:
                probe = Method1ResultItem(subgroup=route, crystal_system=crystal_system_for_number(route.space_group_number), is_maximal=route.is_maximal)
                if self._keep_strain_only_irrep(probe, p_sg):
                    return True
            return False

        kept = []
        for item in items:
            c_routes = item.routes if item.routes is not None else [item.subgroup]
            if item.routes == [] and getattr(item, "route_resolution", "") in {"exact_fixed_space", "affine_only_unresolved_coupled_route"}:
                kept.append(item)
                continue
            if not (active_r := [r for r in c_routes if _route_active(r)]):
                continue
            # The second or later active route can replace the display leader.
            active_r[0].method3_embedding_id = item.subgroup.method3_embedding_id
            active_r[0].method3_route_resolution = item.subgroup.method3_route_resolution
            item.routes, item.subgroup = active_r, active_r[0]
            item.basis = [list(r) for r in (item.subgroup.basis_vectors or [])]
            kept.append(item)
        return distinct_method3_products(kept)

    def _keep_strain_only_irrep(self, item, parent_sg: int) -> bool:
        sg = getattr(item, "subgroup", item)
        if (sg.k_point_label or "").strip().upper() not in {"GM", "G", "Γ", "GAMMA"}:
            return False
        if (sg.irrep_label or "").strip().upper().endswith("-") or int(getattr(sg, "size", 1) or 1) != 1:
            return False
        if not parent_sg or self.structure is None:
            return False
        try:
            parent, strain = self._parent_strain_context()
            if int(parent.space_group_number) != int(parent_sg):
                return False
            emb = embedding_from_identity(sg, parent)
            return analyze_fixed_space(strain, tuple(dict.fromkeys(op.rotation for op in emb.operations))).is_reachable
        except (ArithmeticError, AttributeError, KeyError, TypeError, ValueError):
            return False

    def _parent_strain_context(self):
        if self.structure is None:
            raise RuntimeError("parent structure is not loaded")
        if getattr(self, "_strain_representation_cache", None) is None:
            cfg = getattr(self, "cfg", None) or get_config()
            parent = parent_affine_group(self.structure, symprec=cfg.symmetry_cartesian_tolerance_angstrom, angle_tolerance_degrees=cfg.symmetry_angle_tolerance_degrees)
            rots = tuple(dict.fromkeys(op.rotation for op in parent.operations))
            grp = FiniteGroup.from_operation(rots, identity_matrix(), multiply, name="parent crystallographic point group")
            strain = symmetric_square_representation(RationalRepresentation(grp, rots, name="fractional polar vector"), name="homogeneous symmetric strain")
            self._strain_representation_cache = (parent, strain)
        return self._strain_representation_cache

    def _selected_type_names(self) -> set[str]:
        cfg_t = getattr(self, "distortion_types", None)
        if isinstance(cfg_t, str):
            cfg_t = [cfg_t]
        return {str(v).strip().lower() for v in (cfg_t or [])}

    def _strain_export_data_for_subgroup(self, subgroup: SubgroupInfo) -> StrainExportData | None:
        if "strain" not in self._selected_type_names():
            return None
        if self.structure is None:
            raise RuntimeError("parent structure is not loaded")
        parent, _ = self._parent_strain_context()
        emb = embedding_from_identity(subgroup, parent)
        res = compute_homogeneous_strain_modes([np.asarray(op.rotation, dtype=float) for op in emb.operations], self.structure.lattice.matrix)
        parent_sg = int((getattr(self, "symmetry_info", None) or {}).get("space_group_number") or subgroup.parent_sg or 0)
        if parent_sg <= 0:
            raise RuntimeError("cannot resolve the parent space group for canonical strain modes")
        macro_cache = getattr(self, "_strain_macro_basis_cache", None)
        if macro_cache is None:
            macro_cache = self._strain_macro_basis_cache = {}
        macro = macro_cache.get(parent_sg)
        if getattr(macro, "status", "unresolved") not in {"verified", "partial"}:
            macro = self._iso.get_macroscopic_tensor_basis(parent_sg)
            if getattr(macro, "status", "unresolved") in {"verified", "partial"}:
                macro_cache[parent_sg] = macro
            else:
                macro_cache.pop(parent_sg, None)
        conditioned = replace(macro, invariant_directions=tuple(self._iso.list_invariant_directions(parent_sg, subgroup)))
        return StrainExportData(result=apply_canonical_strain_basis(res, canonical_strain_definitions_from_iso(conditioned)))

    def _parent_rotations(self) -> list[np.ndarray]:
        if self._parent_rotations_cache is None:
            if self.structure is None:
                return [np.eye(3)]
            sga = SpacegroupAnalyzer(self.structure, symprec=self.cfg.symmetry_cartesian_tolerance_angstrom, angle_tolerance=self.cfg.symmetry_angle_tolerance_degrees)
            uniq, seen = [], set()
            for op in sga.get_symmetry_operations(cartesian=False):
                rot = np.asarray(op.rotation_matrix, dtype=float)
                key = tuple(np.round(rot, 6).flat)
                if key not in seen:
                    seen.add(key)
                    uniq.append(rot)
            self._parent_rotations_cache = uniq or [np.eye(3)]
        return self._parent_rotations_cache

    @staticmethod
    def _centering_matrix(letter: str) -> np.ndarray:
        return np.asarray(centering_primitive_matrix(letter), dtype=float)

    def _parent_centering_matrix(self) -> np.ndarray:
        return self._centering_matrix(_centering_letter(self.symmetry_info["space_group_number"]))

    def _conv_to_prim(self) -> np.ndarray:
        if self._conv_to_prim_cache is None:
            self._conv_to_prim_cache = self._parent_centering_matrix()
        return self._conv_to_prim_cache

    def lattice_in_conventional_frame(self, matrix, frame: str = "conventional") -> list[list[float]]:
        m = np.asarray(matrix, dtype=float)
        return (m @ self._conv_to_prim() if frame == "primitive" else m).tolist()

    def _same_lattice_orbit(self, a, b) -> bool:
        return same_lattice_in_point_group_orbit(rational_matrix(a), rational_matrix(b), [rational_matrix(r) for r in self._parent_rotations()])

    def _method1_filtered_subgroups(self) -> list:
        items = [Method1ResultItem(subgroup=sg, crystal_system=crystal_system_for_number(sg.space_group_number), is_maximal=sg.is_maximal) for sg in self._ensure_special_subgroups()]
        return [it.subgroup for it in self._filter_method1_by_types(items, self.distortion_types)]

    @staticmethod
    def _opd_lattice_sort_key(direction: str) -> tuple:
        body = (direction or "").strip().strip("()")
        toks = [p.strip() for p in re.split(r"[;,]", body)] if body else []
        active = [tk not in {"", "0", "0.0"} for tk in toks]
        params = {n.lower() for tk in toks for n in re.findall(r"[A-Za-z]+", tk)}
        return (sum(active), len(params), tuple(-int(v) for v in active), sum(tk.startswith("-") for tk in toks if tk), body.replace(" ", ""))

    def _method1_option_ranks(self, subgroups: list[SubgroupInfo]) -> list[tuple]:
        k_ord: dict[str, int] = {}
        ir_ord: dict[tuple[str, str], int] = {}
        ranks = []
        for seq, sg in enumerate(subgroups):
            kl, irl = sg.k_point_label or "", sg.irrep_label or ""
            ranks.append((k_ord.setdefault(kl, len(k_ord)), ir_ord.setdefault((kl, irl), len(ir_ord)), *self._opd_lattice_sort_key(sg.opd_dir_raw), seq))
        return ranks

    def _standardized_subgroup_lattices(self, subgroup: SubgroupInfo) -> tuple[np.ndarray, np.ndarray]:
        conv_fb = np.asarray(subgroup.basis_vectors, dtype=float)
        prim_fb = self._centering_matrix(_centering_letter(subgroup.space_group_number)) @ conv_fb
        key = (int(subgroup.space_group_number), tuple(np.round(conv_fb, 10).flat))
        if (cached := self._lattice_standardization_cache.get(key)) is not None:
            return cached
        if self.structure is None:
            return conv_fb, prim_fb
        conv, prim = conv_fb, prim_fb
        try:
            p_cart = np.asarray(self.structure.lattice.matrix, dtype=float)
            p_inv = np.linalg.inv(p_cart)
            probe = Structure.from_spacegroup(int(subgroup.space_group_number), Lattice(conv_fb @ p_cart), ["H"], [[0.1234567, 0.2345678, 0.3456789]])
            cell = (np.asarray(probe.lattice.matrix, dtype=float), np.asarray(probe.frac_coords, dtype=float), [1] * len(probe))
            tol = self.cfg.affine_exact_cartesian_tolerance_angstrom
            if (c_cell := spglib.standardize_cell(cell, to_primitive=False, no_idealize=True, symprec=tol)) is not None:
                cand = np.asarray(c_cell[0], dtype=float) @ p_inv
                if self._same_lattice_orbit(cand, conv_fb):
                    conv = cand
            if (p_cell := spglib.standardize_cell(cell, to_primitive=True, no_idealize=True, symprec=tol)) is not None:
                cand = np.asarray(p_cell[0], dtype=float) @ p_inv
                if self._same_lattice_orbit(cand, prim_fb):
                    prim = cand
        except (ValueError, TypeError, np.linalg.LinAlgError):
            pass
        self._lattice_standardization_cache[key] = (conv, prim)
        return conv, prim

    def _distinct_lattices(self, bases, preferred_labels: list[str] | None = None, standardized_kind: str | None = None) -> list[dict]:
        rots = [rational_matrix(r) for r in self._parent_rotations()]
        by_key: dict[tuple, dict] = {}
        classes: list[dict] = []
        for item in bases:
            if isinstance(item, tuple):
                arr, raw_lb = np.asarray(item[0], dtype=float), (item[1] or "").strip()
                rank = item[2] if len(item) > 2 else (len(classes),)
                sg = item[3] if len(item) > 3 else None
            else:
                arr, raw_lb, rank, sg = np.asarray(item, dtype=float), "", (len(classes),), None
            if arr.shape != (3, 3):
                continue
            try:
                okey = canonical_orbit_hnf(rational_matrix(arr), rots)
            except (TypeError, ValueError, ZeroDivisionError):
                continue
            if okey in by_key:
                by_key[okey]["members"].append((arr, raw_lb, rank, sg))
            else:
                cls = {"seed": arr, "orbit_key": okey, "members": [(arr, raw_lb, rank, sg)], "first_index": len(classes)}
                by_key[okey] = cls
                classes.append(cls)

        pref_map: dict[tuple, tuple[int, str, np.ndarray]] = {}
        for i, lab in enumerate(preferred_labels or ()):
            mat = np.asarray(parse_basis_token(lab), dtype=float)
            try:
                pref_map.setdefault(canonical_orbit_hnf(rational_matrix(mat), rots), (i, lab, mat))
            except (TypeError, ValueError, ZeroDivisionError):
                continue

        scored: list[tuple[tuple, dict]] = []
        for cls in classes:
            if (m := pref_map.get(cls["orbit_key"])) is not None:
                sort_key, label, basis = (0, m[0]), m[1], m[2]
            else:
                basis, raw0, rep_rank, sg = min(cls["members"], key=lambda mem: mem[2])
                if standardized_kind and sg is not None:
                    c_b, p_b = self._standardized_subgroup_lattices(sg)
                    cand = c_b if standardized_kind == "conventional" else p_b
                    if self._same_lattice_orbit(cand, cls["seed"]):
                        basis = cand
                label = raw0 or self._format_lattice(tuple(tuple(float(x) for x in r) for r in basis))
                sort_key = (1, rep_rank, cls["first_index"])
            scored.append((sort_key, {"label": label, "basis": [list(map(float, r)) for r in np.asarray(basis)], "candidate_count": len(cls["members"])}))
        scored.sort(key=lambda x: x[0])
        return [opt for _, opt in scored]

    @staticmethod
    def _format_lattice(key: tuple) -> str:
        return ",".join(
            "(" + ",".join(
                str(f.numerator) if f.denominator == 1 else f"{f.numerator}/{f.denominator}"
                for x in r for f in (as_fraction(x),)
            ) + ")"
            for r in key
        )

    def method1_options(self) -> dict:
        subs = self._method1_filtered_subgroups()
        sgs = [{"number": n, "symbol": hm_symbol(n), "schoenflies": schoenflies_symbol(n)} for n in sorted({sg.space_group_number for sg in subs})]
        ranks = self._method1_option_ranks(subs)
        std = _centering_letter(self.symmetry_info["space_group_number"]) != "P"
        conv = self._distinct_lattices([(sg.basis_vectors, "", ranks[i], sg) for i, sg in enumerate(subs)], standardized_kind="conventional" if std else None)
        prim = self._distinct_lattices(
            [(self._centering_matrix(_centering_letter(sg.space_group_number)) @ np.asarray(sg.basis_vectors, dtype=float), "", ranks[i], sg) for i, sg in enumerate(subs)],
            standardized_kind="primitive" if std else None,
        )
        return {"space_groups": sgs, "conventional_lattices": conv, "primitive_lattices": prim}

    # ---- Stage 2: k-points, irreps, subgroups ----

    def list_k_points(self) -> list:
        if self.structure is None:
            raise RuntimeError("请先加载结构 (load_structure)")
        sg_n = self.symmetry_info["space_group_number"]
        kps = self._iso.list_k_points(sg_n)
        if override := KPOINT_OFFICIAL.get(sg_n):
            for kp in kps:
                if (entry := override.get(kp.label.strip())) is not None:
                    kp.kovalev, kp.coordinates = entry[0], list(entry[1])
                    kp.parameters = list(entry[2])
                    kp.is_special = not kp.parameters
        return kps

    def _resolve_k_vector(self, k_point_label: str, k_parameters: list | None = None) -> list[float]:
        if not k_point_label:
            return []
        parent_sg = int((self.symmetry_info or {}).get("space_group_number") or 0)
        params = list(k_parameters or []) or (list(self._selected_subgroup.k_parameters or []) if self._selected_subgroup is not None else [])
        if tokens := official_special_k_coords(parent_sg, k_point_label, None, params or None):
            try:
                return [parse_fraction(c) for c in tokens]
            except (ValueError, IndexError):
                pass
        try:
            kpoints = self._iso.list_k_points(parent_sg)
        except Exception:  # noqa: BLE001
            return []
        for kp in kpoints:
            if kp.label != k_point_label:
                continue
            if not kp.is_special and not params:
                return []
            try:
                coords = list(kp.coordinates or [])
                if params:
                    coords = official_special_k_coords(parent_sg, k_point_label, coords, params) or coords
                return [parse_fraction(c) for c in coords]
            except (ValueError, IndexError):
                return []
        return []

    def list_irreps(self, k_point_label: str, k_parameters: list | None = None) -> list:
        if self.structure is None:
            raise RuntimeError("请先加载结构 (load_structure)")
        return self._iso.list_irreps(self.symmetry_info["space_group_number"], k_point_label, self._resolve_iso_kparams(k_point_label, k_parameters))

    def list_subgroups_at(self, k_point_label: str, irrep_label: str, k_parameters: list | None = None, opd_symbol: str | None = None, generate_if_missing: bool = False) -> list:
        if self.structure is None:
            raise RuntimeError("请先加载结构 (load_structure)")
        self._require_verified_parent_setting()
        subs = self._iso.list_subgroups(
            self.symmetry_info["space_group_number"], k_point_label, irrep_label,
            k_parameters=self._resolve_iso_kparams(k_point_label, k_parameters),
            opd_symbol=opd_symbol, generate_if_missing=generate_if_missing,
        )
        subs = self._filter_subgroups_for_search(subs, k_point_label, k_parameters)
        self._canonicalize_subgroup_cells(subs)
        self._tag_official_kparams(subs, k_parameters)
        self.subgroups = subs
        return self.subgroups

    def list_subgroups_at_kpoint(self, k_point_label: str, k_parameters: list | None = None, generate_if_missing: bool = False) -> list:
        if self.structure is None:
            raise RuntimeError("请先加载结构 (load_structure)")
        self._require_verified_parent_setting()
        raw_types = getattr(self, "distortion_types", None)
        types = normalize_distortion_types(raw_types) if raw_types is not None else ()
        if types:
            require_supported_physical_types(types)
        iso_params = self._resolve_iso_kparams(k_point_label, k_parameters)
        parent_sg = self.symmetry_info["space_group_number"]
        raw_irreps = self._iso.list_irreps(parent_sg, k_point_label, iso_params)
        irreps = [ir for ir in raw_irreps if self._iso._include_irrep(ir, types)] if (types and hasattr(self._iso, "_include_irrep")) else list(raw_irreps)

        want_disp, pre_filtered = "displacive" in types, False
        smodes, wy = getattr(self, "_smodes", None), (self.symmetry_info or {}).get("wyckoff_sites")
        if types and k_point_label != "GM" and not want_disp:
            irreps, pre_filtered = [], True
        elif types and k_point_label != "GM" and want_disp and smodes is not None and wy:
            act = self._displacive_activity(k_point_label, iso_params if self._is_parametric_kpoint(k_point_label) else None,
                                            self._union_scope_species(types))
            irreps, pre_filtered = [ir for ir in irreps if ir.label in act], True

        merged: list = []
        for ir in irreps:
            merged.extend(self._iso.list_subgroups(
                parent_sg, k_point_label, ir.label, k_parameters=iso_params,
                opd_symbol=None, start_index=len(merged), generate_if_missing=generate_if_missing,
            ))
        if not pre_filtered:
            merged = self._filter_subgroups_for_search(merged, k_point_label, k_parameters)
        for j, sg in enumerate(merged):
            sg.index = j
        self._canonicalize_subgroup_cells(merged)
        self._tag_official_kparams(merged, k_parameters)
        self.subgroups = merged
        return merged

    def list_subgroups(self, distortion_type: str | list[str] | None = None) -> list[SubgroupInfo]:
        if self.structure is None:
            raise RuntimeError(t("err.load_first"))
        self.subgroups = self._ensure_special_subgroups()
        print(t("subgroups.found", n=len(self.subgroups)))
        for sg in self.subgroups[:10]:
            print(f"  {sg.describe()}")
        if len(self.subgroups) > 10:
            print(t("subgroups.more", n=len(self.subgroups) - 10))
        return self.subgroups

    # ---- Stage 3: Mode selection & snapshots ----

    def select_path(self, subgroup_idx: int, distortion_type: str | list[str] | None = None) -> PhasePath:
        self.search_method_2(subgroup_idx, distortion_type=distortion_type, number_of_independent_modulations=self.number_of_independent_modulations)
        return self.phase_path

    def _union_scope_species(self, types: list[str], *, distortion_scope: dict | None = None) -> set[str]:
        scoped: set[str] = set()
        for tp in types:
            if tp != "strain":
                scoped |= self._scope_species(tp) if distortion_scope is None else self._scope_species(tp, scope=distortion_scope)
        return scoped

    def _install_special_bush_supercell_modes(self, target: SubgroupInfo) -> None:
        if getattr(target, "k_parameters", None) or getattr(target, "method3_route_resolution", "") == "exact_fixed_space":
            return
        pre, pre_labels = dict(self.mode_displacements_sc or {}), dict(self._mode_label_overrides or {})
        if not self.distortion_modes:
            self.mode_displacements_sc, self._mode_label_overrides = {}, {}
            return
        basis = target.basis_vectors or [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        pg = parent_affine_group(self.structure, symprec=self.cfg.symmetry_cartesian_tolerance_angstrom, angle_tolerance_degrees=self.cfg.symmetry_angle_tolerance_degrees)
        emb = embedding_from_identity(target, pg)
        bush = [m for m in self.distortion_modes if self._mode_session_key(m) not in pre]
        mapped = self._dist_mapper.map_bush_modes_to_supercell(
            self.structure, self.symmetry_info["wyckoff_sites"], bush, basis,
            cartesian_tolerance=self.cfg.symmetry_cartesian_tolerance_angstrom,
            subgroup_operations=emb.operations,
            subgroup_translation_lattice=[[float(v) for v in r] for r in emb.lattice],
            subgroup_context=target,
        ) if bush else {}
        if overlap := set(mapped) & set(pre):
            raise RuntimeError("BUSH and rootless fixed-space modes produced duplicate keys: " + ", ".join(sorted(overlap)))
        self.mode_displacements_sc, self._mode_label_overrides = {**mapped, **pre}, pre_labels

    def _mode_session_key(self, mode: DistortionMode) -> str:
        return str(getattr(mode, "amplitude_key", "") or mode.irrep_label)

    def _require_current_mode_context(self):
        sel, ctx = self._selected_subgroup, self._mode_cache_key
        if sel is None or ctx is None:
            raise RuntimeError("No committed displacement calculation context")
        if ctx != self._mode_context_key(sel, self.number_of_independent_modulations, self.distortion_types, self.distortion_scope):
            raise RuntimeError("Scientific context changed after mode calculation")
        return sel, ctx

    def displacement_snapshot(self) -> DisplacementSnapshot:
        from backend.export import subgroup_identity  # noqa: PLC0415

        if not self.mode_displacements_sc:
            raise RuntimeError("No committed supercell displacement result")
        sel, ctx = self._require_current_mode_context()
        modes = [m for m in self.distortion_modes if self._mode_session_key(m) in self.mode_displacements_sc]
        if fails := self._mode_identity_failures(modes):
            raise UnresolvedModeIdentityError(fails)
        keys = [self._mode_session_key(m) for m in modes]
        if len(keys) != len(set(keys)) or set(keys) != set(self.mode_displacements_sc):
            raise RuntimeError("Displacement columns lack unique declared mode identities")
        sc = self._supercell_for_subgroup(sel)
        for key in keys:
            raw = np.asarray(self.mode_displacements_sc[key], dtype=float)
            if raw.shape != (len(sc), 3) or not np.isfinite(raw).all():
                raise ValueError("Mode snapshot requires finite matching three-vector rows")
            sq = float(np.sum((raw @ sc.lattice.matrix) ** 2))
            if not np.isfinite(sq) or sq <= 0:
                raise ValueError(f"Displacement column {key} must have a positive finite Cartesian norm")

        def _rows(val, n):
            arr = np.asarray(val, dtype=float)
            if arr.shape != (n, 3) or not np.isfinite(arr).all():
                raise ValueError("Mode snapshot requires finite matching three-vector rows")
            return tuple(tuple(float(v) for v in r) for r in arr)

        info = self.symmetry_info or {}
        return DisplacementSnapshot(
            schema="isodistort.displacement-snapshot.v1",
            candidate_identity_json=json.dumps(subgroup_identity(sel), sort_keys=True),
            calculation_context=copy.deepcopy(ctx),
            nmod=int(self.number_of_independent_modulations),
            parent_space_group_number=int(info.get("space_group_number") or 0),
            parent_space_group_symbol=str(info.get("space_group_symbol") or ""),
            child_space_group_symbol=str(sel.space_group_symbol),
            lattice_angstrom=_rows(sc.lattice.matrix, 3),
            fractional_coordinates=_rows(sc.frac_coords, len(sc)),
            species=tuple(s.species_string for s in sc),
            columns=tuple(DisplacementColumn(k, self._mode_label_overrides.get(k) or k, _rows(self.mode_displacements_sc[k], len(sc))) for k in keys),
        )

    def _mode_identity_failures(self, modes) -> list[ModeIdentityFailure]:
        failures: list[ModeIdentityFailure] = []
        for m in modes:
            ident, prov = getattr(m, "mode_identity", None), getattr(m, "microscopic_provenance", None)
            if getattr(ident, "status", None) == "verified" and getattr(ident, "source", None) == "iso_microscopic" and prov is not None:
                continue
            failures.append(ModeIdentityFailure(
                amplitude_key=self._mode_session_key(m),
                orbit_id=str(getattr(ident, "orbit_id", "") or ""),
                global_irrep=str(getattr(ident, "global_irrep", "") or getattr(m, "irrep_label", "") or ""),
                k_coordinates=tuple(str(v) for v in (getattr(ident, "k_coordinates", ()) or ())),
                reason=str(getattr(ident, "reason", "") or ("microscopic_column_provenance_missing" if prov is None else "microscopic_identity_unresolved")),
            ))
        return failures

    def _sync_parametric_session_keys(self) -> None:
        sc = getattr(self, "mode_displacements_sc", None) or {}
        overrides = getattr(self, "_mode_label_overrides", None) or {}
        if not sc:
            return
        if allowed := {self._mode_session_key(m) for m in (self.distortion_modes or [])}:
            sc = {k: v for k, v in sc.items() if k in allowed}
            overrides = {k: v for k, v in overrides.items() if k in allowed}
        self.mode_displacements_sc, self._mode_label_overrides = sc, overrides
        n_parent = len(self.structure) if self.structure is not None else 0
        parent_proj: dict[str, np.ndarray] = {}
        sg = self._selected_subgroup
        if self.structure is not None and sg is not None:
            from backend.method2.superspace import _periodic_species_bijection  # noqa: PLC0415

            basis = np.asarray(sg.basis_vectors or np.eye(3), dtype=float)
            if basis.shape == (3, 3) and abs(abs(np.linalg.det(basis)) - 1.0) < 1e-8:
                child = self._supercell_for_subgroup(sg)
                c2p = _periodic_species_bijection(
                    np.asarray(child.frac_coords, dtype=float) @ basis,
                    np.asarray(self.structure.frac_coords, dtype=float),
                    [str(s.specie) for s in child], [str(s.specie) for s in self.structure],
                    self.structure.lattice, self.cfg.symmetry_cartesian_tolerance_angstrom,
                )
                if c2p is not None:
                    for k, arr in sc.items():
                        vals = np.asarray(arr, dtype=float)
                        if vals.shape == (len(child), 3):
                            proj = np.zeros((n_parent, 3), dtype=float)
                            for ci, pi in enumerate(c2p):
                                proj[pi] = vals[ci] @ basis
                            parent_proj[k] = proj
        for key in sc:
            entry = self.mode_displacements.get(key)
            if entry is None:
                mode = next((m for m in (self.distortion_modes or []) if self._mode_session_key(m) == key), None)
                entry = {"mode": mode, "displacements": np.zeros((n_parent, 3), dtype=float), "wyckoff_letter": mode.wyckoff_site if mode else ""}
                self.mode_displacements[key] = entry
            if key in parent_proj:
                entry["displacements"] = parent_proj[key]
            if key in overrides:
                entry["label"] = overrides[key]

    def _compute_scoped_modes(self, types: list[str], raw_modes: list[DistortionMode], *, distortion_scope: dict | None = None) -> list[DistortionMode]:
        self._require_verified_parent_setting()
        require_supported_physical_types(types)
        self.mode_occupancies = {}
        if not raw_modes:
            return []
        allowed_letters, allowed_orbits = set(), set()
        for tp in (x for x in types if x == "displacive"):
            sp = self._scope_species(tp) if distortion_scope is None else self._scope_species(tp, scope=distortion_scope)
            allowed_letters |= set(self._letters_for_species(sp))
            allowed_orbits |= set(self._orbit_ids_for_species(sp))
        out = []
        for m in raw_modes:
            oid = str(m.wyckoff_orbit_id or "")
            in_scope = (oid in allowed_orbits) if (oid and allowed_orbits) else bool({b.wyckoff_letter for b in m.bush_modes} & allowed_letters)
            if in_scope:
                out.append(replace(m, mode_type="displacive"))
        return out

    # ---- Stage 4-5: Distortion generation ----

    @staticmethod
    def _validated_supercell_displacement(label: str, values, expected_atoms: int) -> np.ndarray:
        arr = np.asarray(values, dtype=float)
        if arr.shape != (int(expected_atoms), 3):
            raise ValueError(f"Mode {label!r} has supercell displacement shape {arr.shape}; expected {(int(expected_atoms), 3)}. Refusing to pad or truncate a crystallographic mode.")
        if not bool(np.all(np.isfinite(arr))):
            raise ValueError(f"Mode {label!r} contains non-finite supercell displacements")
        return arr

    def _auto_export_distorted(self, fname: str) -> Structure:
        paths = self._exporter.auto_export(self.distorted_structure, fname, formats=["cif"])
        if paths:
            print(t("export.default", path=paths[0]))
        return self.distorted_structure

    def generate_distortion(self, irrep_label: str | None = None, amplitude: float | None = None, supercell: list | None = None) -> Structure:
        if not self.mode_displacements and not self.mode_occupancies:
            raise RuntimeError(t("err.select_path_first"))
        if irrep_label is None:
            irrep_label = next(iter({**self.mode_displacements, **self.mode_occupancies}))
        if supercell is None and self.phase_path is not None:
            supercell = self.phase_path.supercell_basis()

        amp_eff = self._dist_engine.default_amplitude if amplitude is None else amplitude
        fname = f"distorted_{irrep_label}" if irrep_label else "distorted"
        if amplitude is not None and irrep_label not in self.mode_occupancies:
            fname = f"{fname}_a{str(amplitude).replace('.', 'p')}"

        if irrep_label in self.mode_displacements_sc:
            if self._selected_subgroup is None:
                raise RuntimeError(t("err.select_path_first"))
            sc = self._supercell_for_subgroup(self._selected_subgroup)
            disp = self._validated_supercell_displacement(irrep_label, self.mode_displacements_sc[irrep_label], len(sc))
            self.distorted_structure = Structure(sc.lattice, sc.species, (np.asarray(sc.frac_coords, dtype=float) + amp_eff * disp) % 1.0, coords_are_cartesian=False)
            self._mark_generated_structure_context()
            print(t("distortion.generated", irrep=irrep_label, amp=amp_eff, n1=len(self.structure), n2=len(self.distorted_structure), r=len(self.distorted_structure) / max(len(self.structure), 1)))
            return self._auto_export_distorted(fname)

        if irrep_label in self.mode_occupancies:
            entry = self.mode_occupancies[irrep_label]
            basis = supercell or entry["basis"]
            if not np.allclose(np.asarray(basis, dtype=float), np.asarray(entry["basis"], dtype=float), atol=1e-8):
                raise ValueError("occupational 模式必须使用与生成时一致的子群超胞基矢")
            self.distorted_structure = self._dist_engine.generate_modes(self.structure, basis, parent_displacements=None, occupancy_patterns=[(entry["pattern"], amp_eff)])
            self._mark_generated_structure_context()
            print(t("distortion.generated", irrep=irrep_label, amp=amp_eff, n1=len(self.structure), n2=len(self.distorted_structure), r=1))
            return self._auto_export_distorted(f"distorted_{irrep_label}")

        if irrep_label not in self.mode_displacements and not any(k.startswith(f"{irrep_label}__") for k in self.mode_displacements):
            raise ValueError(t("mode.invalid", label=irrep_label))
        disp = self._resolve_mode_displacement(irrep_label)
        k_vec = self.phase_path.k_vector if self.phase_path is not None else None
        self.distorted_structure = self._dist_engine.generate_single_mode(self.structure, disp, amplitude, supercell, k_vector=k_vec)
        self._mark_generated_structure_context()
        print(t("distortion.generated", irrep=irrep_label, amp=amplitude, n1=len(self.structure), n2=len(self.distorted_structure), r=len(self.distorted_structure) / len(self.structure)))
        return self._auto_export_distorted(fname)

    def generate_mixed_distortion(self, contributions: dict[str, float], supercell: list | None = None) -> Structure:
        if supercell is None and self.phase_path is not None:
            supercell = self.phase_path.supercell_basis()
        keys = "+".join(sorted(contributions.keys()))
        fname = f"mixed_{keys}" if keys else "mixed"

        if any(lb in self.mode_displacements_sc for lb in contributions):
            if self._selected_subgroup is None:
                raise RuntimeError(t("err.select_path_first"))
            sc = self._supercell_for_subgroup(self._selected_subgroup)
            total = np.zeros((len(sc), 3), dtype=float)
            has_occ = False
            for lb, amp in contributions.items():
                if lb in self.mode_occupancies:
                    has_occ = True
                    continue
                if lb not in self.mode_displacements_sc:
                    raise ValueError(t("mode.invalid", label=lb))
                total += float(amp) * self._validated_supercell_displacement(lb, self.mode_displacements_sc[lb], len(sc))
            if has_occ:
                raise ValueError("parametric complete modes cannot be mixed with occupational patterns in one generate_mixed_distortion call")
            self.distorted_structure = Structure(sc.lattice, sc.species, (np.asarray(sc.frac_coords, dtype=float) + total) % 1.0, coords_are_cartesian=False)
            self._mark_generated_structure_context()
            return self._auto_export_distorted(fname)

        total_disp: np.ndarray | None = None
        occ: list[tuple[np.ndarray, float]] = []
        for lb, amp in contributions.items():
            if lb in self.mode_occupancies:
                entry = self.mode_occupancies[lb]
                if supercell is None:
                    supercell = entry["basis"]
                if not np.allclose(np.asarray(supercell, dtype=float), np.asarray(entry["basis"], dtype=float), atol=1e-8):
                    raise ValueError("occupational 模式必须使用与生成时一致的子群超胞基矢")
                occ.append((entry["pattern"], float(amp)))
            elif lb in self.mode_displacements or any(k.startswith(f"{lb}__") for k in self.mode_displacements):
                contrib = float(amp) * self._resolve_mode_displacement(lb)
                total_disp = contrib if total_disp is None else total_disp + contrib
        if total_disp is None and not occ:
            raise ValueError("未提供任何有效的模式贡献（位移或占据率）")
        self.distorted_structure = self._dist_engine.generate_modes(
            self.structure, supercell, parent_displacements=total_disp, occupancy_patterns=occ or None,
            k_vector=(self.phase_path.k_vector if self.phase_path is not None else None),
        )
        self._mark_generated_structure_context()
        return self._auto_export_distorted(fname)

    # ---- Stage 6: Export ----

    def export(self, filename: str, formats: list | None = None) -> list:
        if self.distorted_structure is None:
            raise RuntimeError(t("err.generate_first"))
        paths = self._exporter.auto_export(self.distorted_structure, filename, formats)
        print(t("export.done", n=len(paths)))
        for p in paths:
            print(f"  {p}")
        return paths

    def _snapshot_distortion_state(self) -> dict:
        return {
            "selected_subgroup": self._selected_subgroup,
            "phase_path": self.phase_path,
            "distortion_modes": list(self.distortion_modes or []),
            "mode_displacements": dict(self.mode_displacements or {}),
            "mode_occupancies": dict(self.mode_occupancies or {}),
            "mode_displacements_sc": dict(getattr(self, "mode_displacements_sc", None) or {}),
            "mode_label_overrides": dict(getattr(self, "_mode_label_overrides", None) or {}),
            "distorted_structure": self.distorted_structure,
            "number_of_independent_modulations": int(getattr(self, "number_of_independent_modulations", 0) or 0),
            "distortion_types": list(self._canonical_distortion_types(getattr(self, "distortion_types", None))),
            "distortion_scope": self._copy_distortion_scope(getattr(self, "distortion_scope", {})),
            "mode_cache_key": getattr(self, "_mode_cache_key", None),
            "generated_structure_cache_key": getattr(self, "_generated_structure_cache_key", None),
        }

    def _restore_distortion_state(self, snap: dict) -> None:
        self._selected_subgroup = snap["selected_subgroup"]
        self.phase_path = snap["phase_path"]
        self.distortion_modes = snap["distortion_modes"]
        self.mode_displacements = snap["mode_displacements"]
        self.mode_occupancies = snap["mode_occupancies"]
        self.mode_displacements_sc = snap.get("mode_displacements_sc") or {}
        self._mode_label_overrides = snap.get("mode_label_overrides") or {}
        self.distorted_structure = snap["distorted_structure"]
        self.number_of_independent_modulations = int(snap.get("number_of_independent_modulations", 0) or 0)
        self._mode_cache_key = snap.get("mode_cache_key")
        self._generated_structure_cache_key = snap.get("generated_structure_cache_key")

    def _export_candidate_failure(self, position: int, subgroup: SubgroupInfo, error: Exception) -> ExportCandidateFailure:
        parent_sg = int(getattr(subgroup, "parent_sg", 0) or (getattr(self, "symmetry_info", None) or {}).get("space_group_number", 0) or 0)
        emb_id = str(getattr(subgroup, "method3_embedding_id", "") or "").strip() or repr(self._method3_embedding_guard_key(subgroup))
        return ExportCandidateFailure(
            position=int(position), candidate_index=int(getattr(subgroup, "index", -1)),
            subgroup_index=int(getattr(subgroup, "subgroup_index", 0) or 0), parent_space_group_number=parent_sg,
            k_point_label=str(getattr(subgroup, "k_point_label", "") or ""),
            k_coordinates=tuple(str(v) for v in (getattr(subgroup, "k_coordinates", None) or ())),
            k_parameters=tuple(str(v) for v in (getattr(subgroup, "k_parameters", None) or ())),
            irrep_label=str(getattr(subgroup, "irrep_label", "") or ""),
            opd_symbol=str(getattr(subgroup, "opd_symbol", "") or ""),
            space_group_number=int(getattr(subgroup, "space_group_number", 0) or 0),
            basis_vectors=tuple(tuple(str(v) for v in r) for r in (getattr(subgroup, "basis_vectors", None) or ())),
            origin=tuple(str(v) for v in (getattr(subgroup, "origin", None) or ())),
            embedding_id=emb_id, error_type=type(error).__name__, message=str(error),
        )

    def _supercell_for_subgroup(self, subgroup) -> Structure:
        if self.structure is None:
            raise RuntimeError("请先加载结构 (load_structure)")
        self._require_verified_parent_setting()
        return build_supercell(self.structure, subgroup.basis_vectors) if (subgroup.basis_vectors and len(subgroup.basis_vectors) == 3) else self.structure.copy()

    def _mode_labels_now(self) -> dict[str, str]:
        labels: dict[str, str] = {}
        parent_sg = int((self.symmetry_info or {}).get("space_group_number") or 0)
        parent_compact = ((hm_symbol(parent_sg) if parent_sg else "") or "P1").replace(" ", "")
        letter_site, orbit_site, letter_lb, orbit_lb, sp_cnt = {}, {}, {}, {}, {}
        for w in (self.symmetry_info or {}).get("wyckoff_sites") or []:
            if not isinstance(w, dict):
                continue
            lt, oid, el = str(w.get("wyckoff_letter") or w.get("letter") or ""), str(w.get("orbit_id") or ""), str(w.get("species") or w.get("element") or "X")
            sp_cnt[el] = sp_cnt.get(el, 0) + 1
            lb = str(w.get("display_label") or f"{el}{sp_cnt[el]}")
            letter_site.setdefault(lt, w)
            letter_lb.setdefault(lt, lb)
            if oid:
                orbit_site[oid], orbit_lb[oid] = w, lb

        entries = self.mode_displacements or {
            str(getattr(m, "amplitude_key", "") or m.irrep_label): {"mode": m, "wyckoff_letter": m.wyckoff_site or ""}
            for m in (self.distortion_modes or [])
        }

        def _fmt_k(x: object) -> str:
            try:
                f = float(x)
                return str(round(f)) if abs(f - round(f)) < 1e-9 else f"{f:g}"
            except (TypeError, ValueError):
                return str(x)

        for key, entry in entries.items():
            mode = entry.get("mode")
            if mode is None:
                continue
            letter = str(entry.get("wyckoff_letter") or "") or (str(key).rsplit("__", 1)[-1] if "__" in str(key) else "")
            ident = getattr(mode, "mode_identity", None)
            if letter and not (ident is not None and getattr(ident, "status", None) == "verified" and getattr(ident, "source", None) == "iso_microscopic" and getattr(ident, "site_irrep", None) and getattr(ident, "component_label", None)):
                reason = str(getattr(ident, "reason", "") or "missing verified ISO microscopic mode identity")
                raise ValueError(f"Cannot export a scientific displacement-mode label for {key!r}: {reason}. Run the ISO microscopic-mode path; site irreps must not be inferred from vector dimension.")
            if ov := (entry.get("label") or self._mode_label_overrides.get(key)):
                labels[key] = ov
                continue
            kl = getattr(mode, "k_point_label", None) or ""
            ek = KPOINT_OFFICIAL.get(parent_sg, {}).get(kl)
            kc = ",".join(str(c) for c in ek[1]) if ek else "0,0,0"
            if kc == "0,0,0" and self.phase_path is not None and getattr(self.phase_path, "k_vector", None):
                pk = self._selected_subgroup.k_point_label if self._selected_subgroup is not None else ""
                if not kl or kl == pk:
                    kc = ",".join(_fmt_k(x) for x in self.phase_path.k_vector)
            elif any(tok.endswith(".0") for tok in kc.split(",")):
                kc = ",".join(_fmt_k(tok) for tok in kc.split(","))
            raw_d = str(getattr(mode, "opd_dir_raw", "") or "") or (str(getattr(self.phase_path, "opd_dir_raw", "") or "") if self.phase_path else "") or ("(a)" if mode.opd_symbol else "")
            direction = (raw_d[1:-1].strip() or "a") if (raw_d.startswith("(") and raw_d.endswith(")")) else (raw_d.strip() or "a")
            path = f"{parent_compact}[{kc}]{mode.irrep_label}({direction})"
            if letter:
                id_lt = str(ident.wyckoff_letter or "")
                if id_lt and id_lt != letter:
                    raise ValueError(f"Verified microscopic mode identity disagrees with the mapped Wyckoff letter for {key!r}: {id_lt!r} != {letter!r}")
                if ident.k_coordinates:
                    kc = ",".join(str(v) for v in ident.k_coordinates)
                path = f"{parent_compact}[{kc}]{ident.global_irrep}({direction})"
                oid = str(ident.orbit_id or getattr(mode, "wyckoff_orbit_id", "") or "")
                site = orbit_site.get(oid) or letter_site.get(letter) or {}
                idx = orbit_lb.get(oid) or letter_lb.get(letter) or f"{site.get('species') or site.get('element') or 'X'}1"
                labels[key] = f"{path}[{idx}:{letter}:dsp]{ident.display_site_irrep}({ident.component_label})"
            else:
                labels[key] = f"{path} [{mode.mode_type} Wyckoff {','.join(sorted({b.wyckoff_letter for b in mode.bush_modes})) or '-'}]"
        for label, entry in self.mode_occupancies.items():
            labels[label] = f"{label} [occupational {entry['mode'].wyckoff_letter}]"
        return labels

    def _resolve_mode_displacement(self, irrep_label: str) -> np.ndarray:
        if irrep_label in self.mode_displacements:
            return np.asarray(self.mode_displacements[irrep_label]["displacements"], dtype=float)
        parts = [np.asarray(e["displacements"], dtype=float) for k, e in self.mode_displacements.items() if k.startswith(f"{irrep_label}__")]
        if not parts:
            raise ValueError(t("mode.invalid", label=irrep_label))
        return np.sum(parts, axis=0)

    def _lifted_mode_displacements(self, subgroup) -> dict[str, np.ndarray]:
        if self.mode_displacements_sc:
            n = len(self._supercell_for_subgroup(subgroup))
            return {lb: self._validated_supercell_displacement(lb, arr, n) for lb, arr in self.mode_displacements_sc.items()}
        if not self.mode_displacements:
            return {}
        basis = subgroup.basis_vectors or [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        p_disp = {lb: np.asarray(e["displacements"], dtype=float) for lb, e in self.mode_displacements.items()}
        _, lifted = self._dist_engine.lift_mode_displacements(self.structure, basis, p_disp, k_vector=(self.phase_path.k_vector if self.phase_path is not None else None))
        return lifted

    @staticmethod
    def _in_child_origin(base: Structure, subgroup: SubgroupInfo) -> Structure:
        """Transport reference positions only. Mode differences are origin independent."""
        shift = child_origin_translation(subgroup.basis_vectors, getattr(subgroup, "origin", None))
        ref = base.copy()
        if np.any(shift):
            ref.translate_sites(range(len(ref)), shift, frac_coords=True, to_unit_cell=True)
        return ref

    def _exact_displacive_child(self, subgroup: SubgroupInfo, operations: tuple[ExactSeitzOperation, ...]):
        if self.structure is None or not self.symmetry_info:
            raise RuntimeError("parent structure is not loaded")
        basis = rational_matrix(subgroup.basis_vectors or identity_matrix())
        origin = tuple(as_fraction(v) for v in (subgroup.origin or (0, 0, 0)))
        orig_f = np.asarray(origin, dtype=float)
        ref = self._in_child_origin(self._supercell_for_subgroup(subgroup), subgroup)
        atom_ids = tuple(f"child-{i + 1:06d}" for i in range(len(ref)))
        tol = float(self.cfg.affine_exact_cartesian_tolerance_angstrom)
        ref_coords, ref_sp, ref_lat = np.asarray(ref.frac_coords, dtype=float), [s.species for s in ref], np.asarray(ref.lattice.matrix, dtype=float)
        try:
            ref_fast = tol * float(np.linalg.norm(np.linalg.inv(ref_lat), ord=2)) < 0.45
        except np.linalg.LinAlgError:
            ref_fast = False

        exact_coords: list[tuple[Fraction, Fraction, Fraction] | None] = [None] * len(ref)
        remaining, reps = set(range(len(ref))), []
        while remaining:
            ri = min(remaining)
            rep_coord = tuple(as_fraction(float(v)) % 1 for v in ref[ri].frac_coords)
            gen = sorted({op.operate(rep_coord) for op in operations})
            rem_same = [i for i in sorted(remaining) if ref_sp[i] == ref[ri].species]
            gen_arr = np.asarray([[float(v) for v in c] for c in gen], dtype=float)
            assign: dict[tuple[Fraction, Fraction, Fraction], int] = {}
            if ref_fast and rem_same:
                diff = gen_arr[:, None, :] - ref_coords[rem_same][None, :, :]
                dists = np.linalg.norm((diff - np.rint(diff)) @ ref_lat, axis=2)
                for gi, c in enumerate(gen):
                    hits = np.flatnonzero(dists[gi] <= tol)
                    if hits.size == 0:
                        raise ValueError(f"exact child orbit has no matching emitted atom within {tol:g} Å")
                    if hits.size > 1:
                        raise ValueError("exact child orbit maps ambiguously to the emitted atom order")
                    assign[c] = rem_same[int(hits[0])]
            else:
                for c, cf in zip(gen, gen_arr, strict=True):
                    cands = sorted((d, i) for i in rem_same if (d := float(ref.lattice.get_distance_and_image(cf, ref_coords[i])[0])) <= tol)
                    if not cands:
                        raise ValueError(f"exact child orbit has no matching emitted atom within {tol:g} Å")
                    if len(cands) > 1:
                        raise ValueError("exact child orbit maps ambiguously to the emitted atom order")
                    assign[c] = cands[0][1]
            members = set(assign.values())
            if len(members) != len(gen):
                raise ValueError("exact child orbit does not map bijectively to atoms")
            if assign.get(rep_coord) != ri:
                raise ValueError("exact child representative did not retain its emitted atom identity")
            reps.append(atom_ids[ri])
            for c, idx in assign.items():
                exact_coords[idx] = c
            remaining.difference_update(members)
        if any(c is None for c in exact_coords):
            raise ValueError("exact child orbits do not cover every emitted atom")
        atoms = tuple(ChildAtom.from_values(aid, c, s.species) for aid, c, s in zip(atom_ids, exact_coords, ref, strict=True) if c is not None)

        sites = list(self.symmetry_info.get("wyckoff_sites") or [])
        p_orbit_by_idx, site_by_orbit = {}, {}
        for site in sites:
            oid = str(site.get("orbit_id") or "").strip()
            if not oid or oid in site_by_orbit:
                raise ValueError("parent physical orbit identities are missing or duplicated")
            site_by_orbit[oid] = site
            for raw_i in site.get("equivalent_indices") or ():
                if (idx := int(raw_i)) in p_orbit_by_idx:
                    raise ValueError("one parent atom belongs to multiple physical orbits")
                p_orbit_by_idx[idx] = oid
        if set(p_orbit_by_idx) != set(range(len(self.structure))):
            raise ValueError("parent physical orbit metadata does not cover every atom")

        p_coords, p_sp, p_lat = np.asarray(self.structure.frac_coords, dtype=float), [s.species for s in self.structure], np.asarray(self.structure.lattice.matrix, dtype=float)
        try:
            p_fast = tol * float(np.linalg.norm(np.linalg.inv(p_lat), ord=2)) < 0.45
        except np.linalg.LinAlgError:
            p_fast = False
        unwrapped_all = np.asarray([[float(v) for v in a.frac] for a in atoms], dtype=float) @ np.asarray(basis, dtype=float) + orig_f
        mappings: list[ParentChildSiteMapping] = []
        child_by_orbit: dict[str, list[str]] = {oid: [] for oid in site_by_orbit}

        if p_fast and atoms:
            p_diff = unwrapped_all[:, None, :] - p_coords[None, :, :]
            p_j = np.rint(p_diff)
            p_dists = np.where(np.asarray([[cs == ps for ps in p_sp] for cs in ref_sp], dtype=bool), np.linalg.norm((p_diff - p_j) @ p_lat, axis=2), np.inf)
            for ci, aid in enumerate(atom_ids):
                hits = np.flatnonzero(p_dists[ci] <= tol)
                if hits.size == 0:
                    raise ValueError(f"child atom {aid!r} has no exact parent-site image")
                order = sorted((float(p_dists[ci, pi]), int(pi), tuple(int(v) for v in p_j[ci, pi])) for pi in hits)
                if len(order) > 1 and abs(order[1][0] - order[0][0]) <= 1.0e-12:
                    raise ValueError(f"child atom {aid!r} has an ambiguous parent-site image")
                _, pi, tr = order[0]
                oid = p_orbit_by_idx[pi]
                child_by_orbit[oid].append(aid)
                mappings.append(ParentChildSiteMapping(aid, pi, oid, tr))
        else:
            for ci, (aid, cs) in enumerate(zip(atom_ids, ref, strict=True)):
                cands = []
                for pi, ps in enumerate(self.structure):
                    if cs.species == ps.species:
                        res, tr_arr = self.structure.lattice.get_distance_and_image(unwrapped_all[ci], ps.frac_coords)
                        if float(res) <= tol:
                            cands.append((float(res), pi, tuple(int(v) for v in tr_arr)))
                cands.sort()
                if not cands:
                    raise ValueError(f"child atom {aid!r} has no exact parent-site image")
                if len(cands) > 1 and abs(cands[1][0] - cands[0][0]) <= 1.0e-12:
                    raise ValueError(f"child atom {aid!r} has an ambiguous parent-site image")
                _, pi, tr = cands[0]
                oid = p_orbit_by_idx[pi]
                child_by_orbit[oid].append(aid)
                mappings.append(ParentChildSiteMapping(aid, pi, oid, tr))

        sp_cnt, orbit_types, used_lb = {}, {}, set()
        for t_idx, (_, site) in enumerate(sorted(enumerate(sites), key=lambda it: (int(it[1].get("display_order", it[0])), it[0])), start=1):
            oid = str(site["orbit_id"])
            sp = str(site.get("species") or site.get("element") or "X")
            sp_cnt[sp] = sp_cnt.get(sp, 0) + 1
            lb = str(site.get("display_label") or f"{sp}{sp_cnt[sp]}").strip()
            if not lb or lb in used_lb:
                raise ValueError("parent orbit export type labels are missing or duplicated")
            used_lb.add(lb)
            orbit_types[oid] = ParentOrbitType(t_idx, lb, tuple(child_by_orbit[oid]))
        return ref, atoms, tuple(reps), tuple(mappings), orbit_types

    def _displacive_export_data_for_subgroup(self, subgroup: SubgroupInfo, lifted: dict[str, np.ndarray], *, final_structure: Structure | None = None) -> DisplaciveExportData | None:
        if not lifted:
            return None
        if self.structure is None or not self.symmetry_info:
            raise RuntimeError("parent structure is not loaded")
        modes = tuple(self.distortion_modes or ())
        if not modes:
            raise ValueError("displacement arrays have no source mode records")
        mode_by_key = {self._mode_session_key(m): m for m in modes}
        if missing := sorted(set(lifted).difference(mode_by_key)):
            raise ValueError("displacement arrays have no source mode records: " + ", ".join(missing))
        emitted = tuple(mode_by_key[k] for k in lifted)
        if unres := self._mode_identity_failures(emitted):
            raise UnresolvedModeIdentityError(unres)

        pg = parent_affine_group(self.structure, symprec=self.cfg.symmetry_cartesian_tolerance_angstrom, angle_tolerance_degrees=self.cfg.symmetry_angle_tolerance_degrees)
        aff = embedding_from_identity(subgroup, pg)
        if aff.hall_number is None:
            raise ValueError("subgroup embedding has no exact Hall setting")
        ops = exact_child_operations(subgroup, aff)
        ref, atoms, reps, mappings, orbit_types = self._exact_displacive_child(subgroup, ops)
        atom_ids = tuple(a.atom_id for a in atoms)
        frame_id = "displacive-child-v1:" + hashlib.sha256(repr(self._method3_embedding_guard_key(subgroup)).encode("utf-8")).hexdigest()
        mapped = self._dist_mapper.map_microscopic_columns_to_supercell(
            self.structure, list(self.symmetry_info.get("wyckoff_sites") or []), emitted,
            subgroup.basis_vectors or [list(r) for r in identity_matrix()],
            subgroup_context=subgroup, frame_id=frame_id, atom_ids=atom_ids,
            cartesian_tolerance=self.cfg.symmetry_cartesian_tolerance_angstrom,
            subgroup_operations=aff.operations, subgroup_translation_lattice=[[float(v) for v in r] for r in aff.lattice],
        )
        mkeys = tuple(c.amplitude_key for c in mapped)
        if set(lifted) != set(mkeys):
            raise ValueError(f"current displacement cache differs from verified ISO columns; missing={sorted(set(mkeys) - set(lifted))}, extra={sorted(set(lifted) - set(mkeys))}")
        cur_cols = tuple(replace(c, displacements=np.asarray(lifted[c.amplitude_key], dtype=float), relation_status="unverified", current_over_canonical_signed_scale=None, cartesian_residual_angstrom=None) for c in mapped)
        verified = verify_mapped_microscopic_columns(mapped, cur_cols, np.asarray(ref.lattice.matrix, dtype=float))
        if any(not np.isclose(float(c.current_over_canonical_signed_scale), 1.0, rtol=2.0e-10, atol=2.0e-12) for c in verified):
            raise ValueError("current displacement amplitudes are not expressed in the canonical ISO column basis")

        labels = self._mode_labels_now()
        raw_modes = tuple(
            RawModeColumn.from_values(
                c.mode_id, idx, frame_id, atom_ids, c.displacements,
                ModeScaleProvenance(
                    source="iso_microscopic_with_verified_bush_domain_extension" if c.domain_extension_evidence is not None else "iso_microscopic_display_distortion",
                    convention="mapped_unmixed_verified_full_domain_extension" if c.domain_extension_evidence is not None else "mapped_unmixed_fractional_source_column",
                    direction_resolved=True, sign_resolved=True,
                ),
                mode_identity=c.mode_identity, microscopic_provenance=c.provenance,
                microscopic_domain_extension=c.domain_extension_evidence, label=labels[c.amplitude_key],
            )
            for idx, c in enumerate(mapped)
        )
        ht = spglib.get_spacegroup_type(int(aff.hall_number))
        if ht is None:
            raise ValueError("subgroup Hall setting cannot be resolved")
        t_cent = next((ch for ch in str(ht.hall_symbol or "").upper() if ch in "PABCIFR"), None)
        if t_cent is None:
            raise ValueError("subgroup Hall setting has no conventional centering")
        frame = ExactChildFrame.from_values(frame_id, ops, np.asarray(ref.lattice.matrix, dtype=float), conventional_basis=identity_matrix(), primitive_translation_basis=centering_primitive_matrix(t_cent))
        exact_tol = self.cfg.affine_exact_cartesian_tolerance_angstrom
        model = build_displacive_cif_model(frame, atoms, reps, raw_modes, amplitudes=(0.0,) * len(raw_modes), cartesian_tolerance_angstrom=exact_tol)

        emitted_final = None
        if final_structure is not None:
            if len(final_structure) != len(ref):
                raise ValueError("generated final structure has a different child atom count")
            if any(fs.species != rs.species for fs, rs in zip(final_structure, ref, strict=True)):
                raise ValueError("generated final structure does not retain the emitted atom order")
            if not np.allclose(np.asarray(final_structure.lattice.matrix, dtype=float), np.asarray(ref.lattice.matrix, dtype=float), rtol=2.0e-12, atol=float(exact_tol)):
                raise ValueError("generated final structure uses a different child lattice")
            emitted_final = self._in_child_origin(final_structure, subgroup)
            diff = np.asarray([
                np.asarray(fs.frac_coords, dtype=float) + np.asarray(ref.lattice.get_distance_and_image(rs.frac_coords, fs.frac_coords)[1], dtype=float) - np.asarray(rs.frac_coords, dtype=float)
                for rs, fs in zip(ref, emitted_final, strict=True)
            ], dtype=float)
            cols = np.column_stack([(np.asarray(m.displacements, dtype=float) * float(nf)).reshape(-1) for m, nf in zip(model.canonical_modes, model.norms.normfactors, strict=True)])
            amps, _, rank, _ = np.linalg.lstsq(cols, diff.reshape(-1), rcond=1.0e-12)
            if rank != len(raw_modes):
                raise ValueError("generated final structure has an underdetermined mode basis")
            cart_res = (diff - (cols @ amps).reshape((-1, 3))) @ np.asarray(ref.lattice.matrix, dtype=float)
            if float(np.max(np.linalg.norm(cart_res, axis=1))) > float(exact_tol):
                raise ValueError("generated final structure is not an exact combination of the canonical ISO modes")
            model = build_displacive_cif_model(frame, atoms, reps, raw_modes, amplitudes=tuple(float(v) for v in amps), cartesian_tolerance_angstrom=exact_tol)

        emb = ExactParentChildEmbedding(
            self.structure, int(self.symmetry_info["space_group_number"]),
            rational_matrix(subgroup.basis_vectors or identity_matrix()),
            tuple(as_fraction(v) for v in (subgroup.origin or (0, 0, 0))),
            mappings, embedding_id=str(getattr(subgroup, "method3_embedding_id", "") or "").strip(),
        )
        ctx_kinds = {m.microscopic_provenance.source_subgroup_context_kind for m in raw_modes}
        prim_sels = {m.microscopic_provenance.source_subgroup_primary_direction_selector for m in raw_modes}
        exp_ctx = "exact_fixed_space" if str(getattr(subgroup, "method3_route_resolution", "")) == "exact_fixed_space" else "single_irrep"
        if ctx_kinds != {exp_ctx}:
            raise ValueError("canonical modes mix or mismatch subgroup context kinds")
        if len(prim_sels) != 1 or (exp_ctx == "exact_fixed_space" and prim_sels != {None}) or (exp_ctx == "single_irrep" and None in prim_sels):
            raise ValueError("canonical modes do not satisfy the subgroup primary-direction contract")
        sg_id = DisplaciveSubgroupIdentity(
            emb,
            irrep_label=(None if exp_ctx == "exact_fixed_space" else str(subgroup.irrep_label)),
            opd_symbol=(None if exp_ctx == "exact_fixed_space" else str(subgroup.opd_symbol)),
            primary_direction_selector=next(iter(prim_sels)),
            target_space_group_number=int(subgroup.space_group_number),
            target_hall_number=int(aff.hall_number), context_kind=exp_ctx,
        )
        subgroup._displacive_embedding_id = emb.embedding_id
        map_by_atom = {m.child_atom_id: m for m in mappings}
        rep_cnt, rep_lb = {}, {}
        for orb in model.orbits:
            oid = map_by_atom[orb.representative_atom_id].parent_orbit_id
            rep_cnt[oid] = rep_cnt.get(oid, 0) + 1
            rep_lb[orb.representative_atom_id] = f"{orbit_types[oid].type_label}_{rep_cnt[oid]}"
        return DisplaciveExportData(
            model=model, embedding=emb, subgroup_identity=sg_id, reference_structure=ref, final_structure=emitted_final,
            representative_labels=rep_lb, parent_orbit_types=orbit_types, coordinate_tolerance_angstrom=exact_tol,
        )

    def _spec_for_subgroup(self, subgroup, *, use_current_modes: bool, use_generated_structure: bool, note: str = "", folder_name: str = "") -> SubgroupExportSpec:
        self._require_verified_parent_setting()
        self._require_resolved_route(subgroup)
        structure = self._supercell_for_subgroup(subgroup)
        cif_s = self.distorted_structure if (use_generated_structure and self.distorted_structure is not None) else None
        lifted = self._lifted_mode_displacements(subgroup) if use_current_modes else {}
        p_sg = int((self.symmetry_info or {}).get("space_group_number") or 0)
        p_sym = (hm_symbol(p_sg) or str((self.symmetry_info or {}).get("space_group_symbol") or "")) if self.symmetry_info else ""
        wy = self.symmetry_info.get("wyckoff_sites") if self.symmetry_info else None
        wy_lines = list(wl) if (wl := self.parent_wyckoff_display()) else None
        strain_data = self._strain_export_data_for_subgroup(subgroup)
        disp_data = self._displacive_export_data_for_subgroup(subgroup, lifted, final_structure=cif_s)
        if disp_data is not None:
            return SubgroupExportSpec(
                subgroup=subgroup, note=note, folder_name=folder_name, parent_wyckoff_sites=wy, parent_wyckoff_lines=wy_lines,
                distortion_types=list(self.distortion_types or []), strain_data=strain_data, displacive_data=disp_data,
                require_verified_displacive_data=True,
            )
        return SubgroupExportSpec(
            subgroup=subgroup, structure=structure, parent_structure=self.structure, parent_sg=p_sg, parent_symbol=p_sym,
            mode_displacements_sc=lifted or None, mode_labels=self._mode_labels_now() if lifted else None,
            note=note, folder_name=folder_name, cif_structure=cif_s, parent_wyckoff_sites=wy, parent_wyckoff_lines=wy_lines,
            distortion_types=list(self.distortion_types or []), strain_data=strain_data, require_verified_displacive_data=bool(lifted),
        )

    @staticmethod
    def _export_folder_method(export_method: int | str | None, use_opd_line_folders: bool | None) -> int:
        if use_opd_line_folders is not None:
            legacy = 1 if use_opd_line_folders else 2
            if export_method is not None and parse_export_method(export_method) != legacy:
                raise ValueError("export_method conflicts with legacy use_opd_line_folders")
            return legacy
        return parse_export_method(export_method)

    def _collect_export_specs(
        self, items: list, formats: list[str], compute_missing_modes: bool, *,
        export_method: int | str | None = None, reserved_folder_names: set[str] | None = None,
        use_opd_line_folders: bool | None = None, number_of_independent_modulations: int | None = None,
        allow_unresolved_identities: bool = False, progress_callback: Callable[[dict], None] | None = None,
        cancel_check: Callable[[], bool] | None = None,
    ) -> list[SubgroupExportSpec] | ExportBatchPlan:
        self._require_verified_parent_setting()
        method = self._export_folder_method(export_method, use_opd_line_folders)
        need_modes = any(fmt != "cif" for fmt in formats)
        snap = self._snapshot_distortion_state()
        export_nmod = snap["number_of_independent_modulations"] if number_of_independent_modulations is None else validate_modulation_count(number_of_independent_modulations)
        if export_nmod < 0:
            raise ValueError("number_of_independent_modulations must be >= 0")
        sel_id = self._method3_embedding_guard_key(snap["selected_subgroup"]) if snap["selected_subgroup"] is not None else None
        export_types, export_scope = list(snap["distortion_types"]), self._copy_distortion_scope(snap["distortion_scope"])
        used, specs, failures, skipped, cancelled = set(reserved_folder_names or ()), [], [], [], []
        started = time.monotonic()

        def _prog(p: dict) -> None:
            if progress_callback is not None:
                try:
                    progress_callback(dict(p))
                except Exception:  # noqa: BLE001
                    pass

        _prog({"phase": "preparing", "total": len(items), "completed": 0, "successful": 0, "ineligible": 0, "failed": 0, "estimated_remaining_seconds": None})
        try:
            for pos, sg in enumerate(items, start=1):
                if cancel_check is not None and cancel_check():
                    for rpos, rem in enumerate(items[pos - 1:], start=pos):
                        cancelled.append(self._export_candidate_failure(rpos, rem, ExportCancelledError("batch cancelled before this candidate was prepared")))
                    _prog({"phase": "cancelled", "total": len(items), "completed": pos - 1, "successful": len(specs), "ineligible": len(skipped) + len(cancelled), "failed": len(failures), "estimated_remaining_seconds": 0.0})
                    break
                seq = (idx_v + 1) if (idx_v := int(getattr(sg, "index", -1))) >= 0 else pos
                folder = unique_folder_name(sg, used, export_method=method, sequence=seq)
                t_id = self._method3_embedding_guard_key(sg)
                t_ctx = self._mode_context_key(sg, export_nmod, export_types, export_scope)
                cur_match = sel_id is not None and t_id == sel_id and snap["mode_cache_key"] == t_ctx
                gen_match = cur_match and snap["generated_structure_cache_key"] == t_ctx and snap["distorted_structure"] is not None
                note, computed, attempted, c_stat, c_etype, c_emsg = "", False, False, "ready", None, None
                _prog({"phase": "candidate", "total": len(items), "completed": pos - 1, "position": pos, "candidate_index": idx_v, "irrep_label": str(getattr(sg, "irrep_label", "") or ""), "opd_symbol": str(getattr(sg, "opd_symbol", "") or ""), "successful": len(specs), "ineligible": len(skipped), "failed": len(failures)})
                try:
                    if need_modes and compute_missing_modes and not cur_match:
                        attempted = True
                        res = self.search_method_2(sg.index, distortion_type=export_types, number_of_independent_modulations=export_nmod, candidates=[sg], distortion_scope=export_scope)
                        r_sg, s_sg = getattr(res, "subgroup", None), getattr(self, "_selected_subgroup", None)
                        if any(r is not None and self._method3_embedding_guard_key(r) != t_id for r in (r_sg, s_sg)):
                            raise RuntimeError("Method 2 returned a different scientific subgroup than the requested export candidate")
                        if r_sg is None and s_sg is None:
                            raise RuntimeError("Method 2 did not identify the computed subgroup")
                        computed = True
                        if not self.mode_displacements and not self.mode_occupancies and not self.mode_displacements_sc:
                            note = "no displacement modes for this path (empty BUSH/smodes table)"
                    spec = self._spec_for_subgroup(sg, use_current_modes=(need_modes and (cur_match or computed)), use_generated_structure=(gen_match and not computed), note=note, folder_name=folder)
                    if getattr(spec, "mode_displacements_sc", None) and getattr(spec, "displacive_data", None) is None:
                        raise ValueError("non-empty displacement modes lack verified identity, frame, atom-order and source-column provenance")
                    specs.append(spec)
                except UnresolvedModeIdentityError as exc:
                    c_stat, c_etype, c_emsg = "ineligible", type(exc).__name__, str(exc)
                    skipped.append(self._export_candidate_failure(pos, sg, exc))
                except Exception as exc:  # noqa: BLE001
                    c_stat, c_etype, c_emsg = "failed", type(exc).__name__, str(exc)
                    failures.append(self._export_candidate_failure(pos, sg, exc))
                finally:
                    if attempted:
                        self._restore_distortion_state(snap)
                    el = max(time.monotonic() - started, 0.0)
                    _prog({"phase": "candidate_complete", "total": len(items), "completed": pos, "position": pos, "candidate_index": idx_v, "candidate_status": c_stat, "candidate_error_type": c_etype, "candidate_error_message": c_emsg, "successful": len(specs), "ineligible": len(skipped), "failed": len(failures), "elapsed_seconds": el, "estimated_remaining_seconds": (el / pos) * (len(items) - pos)})
        finally:
            self._restore_distortion_state(snap)
        if failures or (skipped and not allow_unresolved_identities):
            raise ExportPreparationError(method, [*failures, *skipped, *cancelled])
        if allow_unresolved_identities or cancelled:
            return ExportBatchPlan(tuple(specs), (*skipped, *cancelled))
        return specs

    def _prepare_export_batch(self, formats, subgroups, compute_missing_modes, export_method, use_opd_line_folders, nmod, progress_callback, cancel_check, reserved=None):
        if self.structure is None:
            raise RuntimeError("请先加载结构 (load_structure)")
        self._require_verified_parent_setting()
        method = self._export_folder_method(export_method, use_opd_line_folders)
        fmts = parse_export_formats(formats)
        items = list(subgroups if subgroups is not None else self.subgroups)
        if not items:
            raise RuntimeError(f"没有可导出的 Method {method} 子群；请先完成该 Method 的子群计算")
        collected = self._collect_export_specs(
            items, fmts, compute_missing_modes, export_method=method, reserved_folder_names=reserved,
            number_of_independent_modulations=nmod, allow_unresolved_identities=(method == 2 and compute_missing_modes),
            progress_callback=progress_callback, cancel_check=cancel_check,
        )
        specs, skipped = (list(collected.specs), collected.skipped) if isinstance(collected, ExportBatchPlan) else (collected, ())
        return method, fmts, items, specs, render_export_batch(method, specs, fmts, self._export_candidate_failure), _export_failure_report_payloads(method, len(items), len(specs), tuple(skipped))

    def export_subgroups(
        self, dest_dir: str | Path, formats: list | str | None = None, subgroups: list | None = None,
        compute_missing_modes: bool = False, *, export_method: int | str | None = None,
        stable_case_id: str | None = None, use_opd_line_folders: bool | None = None,
        number_of_independent_modulations: int | None = None,
        progress_callback: Callable[[dict], None] | None = None, cancel_check: Callable[[], bool] | None = None,
    ) -> list:
        if self.structure is None:
            raise RuntimeError("请先加载结构 (load_structure)")
        self._require_verified_parent_setting()
        method = self._export_folder_method(export_method, use_opd_line_folders)
        items_preview = list(subgroups if subgroups is not None else self.subgroups)
        if not items_preview:
            raise RuntimeError(f"没有可导出的 Method {method} 子群；请先完成该 Method 的子群计算")
        dest = Path(dest_dir)
        folder_root = (dest / method3_case_folder(items_preview, stable_case_id)) if method == 3 else dest
        reserved = _published_export_folder_names(folder_root)
        method, _, _, _, rendered, root_payloads = self._prepare_export_batch(
            formats, subgroups, compute_missing_modes, export_method, use_opd_line_folders,
            number_of_independent_modulations, progress_callback, cancel_check, reserved=reserved,
        )
        paths = publish_export_batch(method, folder_root, rendered, self._export_candidate_failure, root_payloads)
        print(t("export.done", n=len(paths)))
        return paths

    def export_subgroups_zip(
        self, formats: list | str | None = None, subgroups: list | None = None, compute_missing_modes: bool = False,
        wrapping: str | None = None, *, export_method: int | str | None = None, stable_case_id: str | None = None,
        use_opd_line_folders: bool | None = None, number_of_independent_modulations: int | None = None,
        progress_callback: Callable[[dict], None] | None = None, cancel_check: Callable[[], bool] | None = None,
    ) -> bytes:
        method, fmts, items, specs, rendered, root_payloads = self._prepare_export_batch(
            formats, subgroups, compute_missing_modes, export_method, use_opd_line_folders,
            number_of_independent_modulations, progress_callback, cancel_check,
        )
        eff_wrap = method3_case_folder(items, stable_case_id) if (method == 3 and not wrapping) else wrapping
        try:
            return build_export_zip(specs, fmts, wrapping=eff_wrap, rendered_batch=rendered, root_payloads=root_payloads)
        except Exception as exc:
            raise ExportPreparationError(method, [self._export_candidate_failure(pos, sp.subgroup, exc) for pos, sp in enumerate(specs, start=1)]) from exc

    # ---- Domains ----

    def generate_domains(self) -> list:
        if self.phase_path is None or self._selected_subgroup is None:
            raise RuntimeError(t("err.domains_need_path"))
        domains = self._domain_gen.generate_domains(self.phase_path, self._selected_subgroup)
        print(t("domains.found", n=len(domains)))
        return domains

    # ---- Search Methods 1-4 ----

    def search_method_1(
        self, distortion_types: str | list[str] | None = None, crystal_system: str | None = None,
        subgroup_space_group: int | None = None, lattice: list[list[float]] | None = None,
        maximal_subgroup_only: bool = False, lattice_kind: str = "conventional",
    ):
        if self.structure is None:
            raise RuntimeError("请先加载结构 (load_structure)")
        self._require_verified_parent_setting()
        if lattice_kind not in {"conventional", "primitive"}:
            raise ValueError(f"Unknown Method 1 lattice kind: {lattice_kind}")
        query = Method1Query(
            distortion_types=distortion_types, crystal_system=crystal_system, subgroup_space_group=subgroup_space_group,
            lattice=None, maximal_subgroup_only=maximal_subgroup_only, parent_rotations=[r.tolist() for r in self._parent_rotations()],
        )
        res = self._filter_method1_by_types(
            self._method1.search(self.symmetry_info["space_group_number"], query, subgroups=self._ensure_special_subgroups()),
            query.distortion_types or self.distortion_types,
        )
        if lattice is not None:
            sel = np.asarray(lattice, dtype=float)
            if sel.shape != (3, 3) or abs(np.linalg.det(sel)) < 1e-8:
                raise ValueError("Method 1 lattice must be a nonsingular 3x3 matrix")
            res = [
                it for it in res
                if self._same_lattice_orbit(
                    (self._centering_matrix(_centering_letter(it.subgroup.space_group_number)) @ np.asarray(it.subgroup.basis_vectors, dtype=float))
                    if lattice_kind == "primitive" else it.subgroup.basis_vectors,
                    sel,
                )
            ]
        self.subgroups = [it.subgroup for it in res]
        print(t("method1.result", n=len(res)))
        return res

    def search_method_2(
        self, subgroup_idx: int, distortion_type: str | list[str] | None = None,
        number_of_independent_modulations: int = 0, number_of_superposed_irreps: int = 1,
        *, candidates: list[SubgroupInfo] | None = None, distortion_scope: dict | None = None,
    ):
        if self.structure is None:
            raise RuntimeError("请先加载结构 (load_structure)")
        self._require_verified_parent_setting()
        nmod = validate_modulation_count(number_of_independent_modulations)
        req_nsup = validate_single_irrep_count(number_of_superposed_irreps)
        types = normalize_distortion_types(getattr(self, "distortion_types", None) if distortion_type is None else distortion_type)
        require_supported_physical_types(types)
        active_scope = self._copy_distortion_scope(getattr(self, "distortion_scope", {}) if distortion_scope is None else distortion_scope)

        if candidates is None and not self.subgroups:
            self.list_subgroups(distortion_type=distortion_type)
        pool = list(candidates) if candidates is not None else self.subgroups
        if not pool:
            raise RuntimeError("没有可用于 Method 2 的子群候选")
        matches = [c for c in pool if c.index == subgroup_idx]
        if not matches:
            raise ValueError(f"Subgroup index {subgroup_idx} not found")
        if len(matches) != 1:
            raise ValueError(f"Subgroup index {subgroup_idx} is ambiguous in the candidate pool")
        sel_cand = matches[0]
        self._require_resolved_route(sel_cand)

        self.number_of_independent_modulations = nmod
        query = Method2Query(subgroup_idx=subgroup_idx, distortion_type=types, number_of_independent_modulations=nmod, number_of_superposed_irreps=req_nsup)
        parent_sg = self.symmetry_info["space_group_number"]
        scoped_sp = self._union_scope_species([tp for tp in types if tp == "displacive"], distortion_scope=active_scope)
        kpoints = []
        if (iso_b := getattr(self, "_iso", None)) is not None:
            try:
                kpoints = iso_b.list_k_points(parent_sg)
            except Exception:  # noqa: BLE001
                kpoints = []
        res = self._method2.search(
            parent_sg, pool, query,
            wyckoff_letters=self._letters_for_species(scoped_sp), wyckoff_orbit_ids=self._orbit_ids_for_species(scoped_sp) or None,
            structure=self.structure, wyckoff_sites=(self.symmetry_info or {}).get("wyckoff_sites"),
            smodes=getattr(self, "_smodes", None), kpoints=kpoints, symmetry_info=self.symmetry_info,
        )
        r_sg = getattr(res, "subgroup", None)
        if r_sg is None or self._method3_embedding_guard_key(r_sg) != self._method3_embedding_guard_key(sel_cand):
            raise RuntimeError("Method 2 search returned a subgroup with a different scientific identity")
        meta = getattr(res, "metadata", None) or {}
        if meta.get("supercell_displacements"):
            self.mode_displacements_sc = dict(meta["supercell_displacements"])
            self._mode_label_overrides = dict(meta.get("mode_labels") or {})
        else:
            self.mode_displacements_sc, self._mode_label_overrides = {}, {}

        self.phase_path = PhasePath.from_subgroup(parent_sg, res.subgroup, types)
        self.phase_path.k_vector = self._resolve_k_vector(res.subgroup.k_point_label, list(res.subgroup.k_parameters or []))
        self.phase_path.validate()
        self._selected_subgroup = res.subgroup
        self.distortion_modes = self._compute_scoped_modes(types, raw_modes=res.modes, distortion_scope=active_scope)
        self.mode_displacements = {}
        self._install_special_bush_supercell_modes(res.subgroup)
        self._sync_parametric_session_keys()

        emitted_keys = set(self.mode_displacements_sc or self.mode_displacements)
        emitted_modes = [m for m in self.distortion_modes if self._mode_session_key(m) in emitted_keys]
        id_fails = self._mode_identity_failures(emitted_modes)
        id_status = ("unresolved" if id_fails else "verified") if emitted_modes else "not_applicable"
        res.metadata["mode_identity_status"] = id_status
        res.metadata["mode_identity_failures"] = [asdict(f) for f in id_fails]
        res.metadata["export_ready"] = not id_fails
        res.subgroup.mode_identity_status = id_status
        res.subgroup.mode_identity_failures = tuple(id_fails)
        self.distortion_types, self.distortion_scope = list(types), self._copy_distortion_scope(active_scope)
        self._mode_cache_key = self._mode_context_key(res.subgroup, nmod, types, active_scope)
        self.distorted_structure = None
        self._generated_structure_cache_key = None
        print(t("method2.result", idx=subgroup_idx, n=len(self.mode_displacements) + len(self.mode_occupancies)))
        return res

    def search_method_3(
        self, distortion_types: str | list[str] | None = None, point_group: str | None = None,
        space_group_type: int | None = None, supercell_basis: list[list[str | int | float]] | None = None,
        direct_sublattice_centering: str | None = None, lattice_type: str = "direct",
        generate_if_missing: bool = False, resolve_coupled_routes: bool = True, include_affine_only_diagnostics: bool = False,
    ):
        if self.structure is None:
            raise RuntimeError("请先加载结构 (load_structure)")
        self._require_verified_parent_setting()
        if lattice_type != "direct":
            raise ValueError("本地引擎暂不支持 reciprocal（倒易空间超格）模式，请使用 direct（实空间子格）。官网该选项的完整实现在后续版本中支持。")
        norm_types = normalize_distortion_types(distortion_types or self.distortion_types)
        disp_sp = tuple(sorted(self._scope_species("displacive"))) if "displacive" in norm_types else None
        query = Method3Query(
            distortion_types=norm_types, point_group=point_group, space_group_type=space_group_type,
            supercell_basis=supercell_basis, direct_sublattice_centering=direct_sublattice_centering,
            lattice_type=lattice_type, parent_rotations=[r.tolist() for r in self._parent_rotations()],
            parent_structure=self.structure, symmetry_tolerance=self.cfg.symmetry_cartesian_tolerance_angstrom,
            symmetry_angle_tolerance_degrees=self.cfg.symmetry_angle_tolerance_degrees,
            affine_exact_tolerance=self.cfg.affine_exact_cartesian_tolerance_angstrom,
            fractional_coordinate_tolerance=self.cfg.fractional_coordinate_tolerance,
            generate_if_missing=generate_if_missing, resolve_coupled_routes=resolve_coupled_routes,
            include_affine_only_diagnostics=include_affine_only_diagnostics, displacive_species=disp_sp,
        )
        res = self._filter_method3_routes_by_types(
            self._method3.search(self.symmetry_info["space_group_number"], query),
            query.distortion_types or self.distortion_types,
        )
        self._unresolved_method3_embedding_keys = set()
        for item in res:
            resolution = getattr(item, "route_resolution", "known_single_ir")
            item.subgroup.method3_route_resolution = resolution
            if emb_id := str(getattr(item, "embedding_id", "") or "").strip():
                item.subgroup.method3_embedding_id = emb_id
            if resolution == "affine_only_unresolved_coupled_route":
                self._unresolved_method3_embedding_keys.add(self._method3_embedding_guard_key(item.subgroup))
        self.subgroups = [it.subgroup for it in res]
        print(t("method3.result", n=len(res)))
        return res

    def search_method_4(
        self, distorted_cif_path: str | Path, atom_matching_method: str = "nearest-site",
        robust_distance_threshold: float = 0.25, provided_origin_shift: list[float] | None = None,
        *, number_of_independent_modulations: int | None = None,
    ):
        if self.structure is None:
            raise RuntimeError("请先加载母相结构 (load_structure)")
        if not self.mode_displacements and not self.mode_displacements_sc:
            raise RuntimeError("请先通过 select_path 或 search_method_2 计算模式")
        selected, _ = self._require_current_mode_context()
        if number_of_independent_modulations is not None and validate_modulation_count(number_of_independent_modulations) != self.number_of_independent_modulations:
            raise ValueError("Requested nmod differs from the committed mode basis; recompute modes")

        dist = read_cif(distorted_cif_path)
        parent, mode_disp = self._method4_reference_modes(dist)
        # Normalize in the committed, unstrained mode frame. A daughter
        # may be encoded in P1, or regain extra translations at zero amplitude.
        p2c = rational_matrix(selected.basis_vectors or identity_matrix())
        parent_primitive = centering_primitive_matrix(_centering_letter(self.symmetry_info["space_group_number"]))
        child_centering = _centering_letter(selected.space_group_number)
        child_primitive = multiply(centering_primitive_matrix(child_centering), p2c)
        relative = multiply(child_primitive, inverse(parent_primitive))
        if not is_integral(relative):
            raise ValueError("Method 4 selected child translations are not a sublattice of the parent")
        d_mult = centering_multiplicity(child_centering)
        sc_size = abs(int(determinant(relative)))

        strain_data = None
        if "strain" in self._selected_type_names():
            strain_data = self._strain_export_data_for_subgroup(selected)

        query = Method4Query(
            atom_matching_method=atom_matching_method, robust_distance_threshold=robust_distance_threshold,
            provided_origin_shift=provided_origin_shift, primitive_cell_multiplicity=d_mult, supercell_size=sc_size,
            reference_parent_lattice=np.asarray(self.structure.lattice.matrix, dtype=float).tolist(),
            parent_to_child_basis=np.asarray(p2c, dtype=float).tolist(),
            strain_mode_labels=([lb for _, lb, _ in strain_data.items()] if strain_data is not None else None),
            strain_mode_irrep_labels=([str(m.irrep_label) for m in strain_data.result.modes] if strain_data is not None else None),
            strain_mode_q_raw=([m.q_raw.tolist() for m in strain_data.result.modes] if strain_data is not None else None),
            strain_mode_q_unit=([m.q_unit.tolist() for m in strain_data.result.modes] if strain_data is not None else None),
            strain_rotations_fractional=(() if strain_data is None else strain_data.result.rotations_fractional),
            strain_mode_normfactors=([float(m.normfactor) for m in strain_data.result.modes] if strain_data is not None else None),
        )
        res = ModeDecomposer().method_4_decompose(parent, dist, mode_disp, query)
        if res.metadata.get("assignment_tie_species"):
            raise ValueError("Equally good atom assignments make signed mode amplitudes ambiguous. Check the origin and atom mapping.")
        if res.metadata.get("nearest_image_tie_indices"):
            raise ValueError("Equally near periodic images make signed mode amplitudes ambiguous. Check the origin and atom mapping.")
        print(t("method4.result", n=len(res.amplitudes), rms=res.rms_residual))
        return res

    def _method4_reference_modes(self, distorted: Structure) -> tuple[Structure, dict[str, np.ndarray]]:
        if self.structure is None:
            raise RuntimeError("请先加载母相结构 (load_structure)")
        p_modes = {k: v["displacements"] for k, v in self.mode_displacements.items()}
        phase_path = getattr(self, "phase_path", None)
        k_vec = phase_path.k_vector if phase_path is not None else None
        if (sg := self._selected_subgroup) is not None:
            if self.mode_displacements_sc:
                ref = self._supercell_for_subgroup(sg)
                lifted = {k: self._validated_supercell_displacement(k, v, len(ref)) for k, v in self.mode_displacements_sc.items()}
            else:
                ref, lifted = self._dist_engine.lift_mode_displacements(
                    self.structure, sg.basis_vectors or np.eye(3).tolist(), p_modes, k_vector=k_vec)
            return self._in_child_origin(ref, sg), lifted
        if len(distorted) == len(self.structure):
            return (self.structure, p_modes) if k_vec is None else self._dist_engine.lift_mode_displacements(self.structure, np.eye(3), p_modes, k_vector=k_vec)
        return self._dist_engine.lift_mode_displacements(self.structure, self._resolve_distorted_supercell_basis(distorted), p_modes, k_vector=k_vec)

    def _resolve_distorted_supercell_basis(self, distorted: Structure) -> np.ndarray:
        n_p, n_d = len(self.structure), len(distorted)
        cands: list[np.ndarray] = []
        if self.phase_path is not None and self.phase_path.basis_vectors:
            cands.append(np.asarray(self.phase_path.supercell_basis(), dtype=float))
        try:
            cands.append(np.asarray(distorted.lattice.matrix, dtype=float) @ np.linalg.inv(np.asarray(self.structure.lattice.matrix, dtype=float)))
        except np.linalg.LinAlgError:
            pass
        for b in cands:
            if b.shape == (3, 3) and np.allclose(b, np.round(b), atol=1e-4):
                det = abs(round(float(np.linalg.det(b))))
                if det >= 1 and n_p * det == n_d:
                    return np.round(b).astype(int)
        raise ValueError(f"畸变结构与母相原子数不一致，且无法确定超胞关系（母相 {n_p} 原子，畸变 {n_d} 原子）；请确认畸变结构是当前母相/所选子群的超胞。")
