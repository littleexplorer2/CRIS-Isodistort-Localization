"""Application workflows shared by transport adapters."""
from __future__ import annotations

import contextlib
import copy
import logging
import re
import threading
import uuid
from collections import Counter
from collections.abc import Callable
from dataclasses import dataclass
from enum import Enum
from pathlib import Path

import numpy as np

from application.session import IsoDistort
from backend.export import parse_export_formats, parse_export_method
from backend.messages import MESSAGES
from backend.models.phase_path import validate_modulation_count
from backend.utils import get_config
from backend.utils.schoenflies import hm_symbol, schoenflies_symbol

from .inputs import action_input, export_job_id, nonnegative_integer, query_value
from .jobs import ExportJobs
from .wire import response_data

_COUPLED_METHOD2_UNSUPPORTED = (
    "Method 2 with more than one superposed IR component is not implemented "
    "locally. Choose one component or use the official ISODISTORT website; "
    "independent single-IR subgroup tables cannot be combined."
)


def _require_single_method2_component(data: dict) -> None:
    counts: dict[str, int] = {}
    if "nsup" in data:
        raw_nsup = data["nsup"]
        if type(raw_nsup) is not int:
            raise ValueError("nsup must be a JSON integer")
        if raw_nsup < 1:
            raise ValueError("nsup must be a positive integer")
        counts["nsup"] = raw_nsup
    for key in ("components", "kpoints"):
        if (vals := data.get(key)) is None:
            continue
        if not isinstance(vals, list):
            raise ValueError(f"{key} must be a list of Method 2 components")
        if not vals:
            raise ValueError(f"{key} must contain at least one Method 2 component")
        counts[key] = len(vals)
    if any(c > 1 for c in counts.values()):
        raise ValueError(_COUPLED_METHOD2_UNSUPPORTED)
    if len(set(counts.values())) > 1:
        raise ValueError("inconsistent Method 2 component counts: " + ", ".join(f"{k}={v}" for k, v in counts.items()))


class WebSession:
    """Single-user live session owning one lazy-initialized IsoDistort instance."""

    def __init__(self) -> None:
        self._iso = None
        self.parent_upload_path: Path | None = None
        self.revision = 0
        self.distortion_types: list[str] = ["strain", "displacive"]
        self.distortion_scope: dict[str, list[str]] = {
            "displacive": ["*"], "occupational": [], "strain": [], "magnetic": [], "rotational": [],
        }
        self.method1: list = []
        self.method2 = None
        self.method3: list = []
        self.method2_subgroups: list = []

    @property
    def iso(self):
        if self._iso is None:
            self._iso = IsoDistort()
        return self._iso

    def stage(self, *, replace_parent: bool = False) -> WebSession:
        staged = WebSession()
        if replace_parent:
            staged.revision = self.revision
            staged.distortion_types, staged.distortion_scope = copy.deepcopy((self.distortion_types, self.distortion_scope))
            return staged
        staged.__dict__.update(copy.deepcopy({k: v for k, v in vars(self).items() if k != "_iso"}))
        if self._iso is not None:
            staged._iso = self._iso.snapshot_for_action()
        return staged

    def close(self) -> None:
        if self._iso is not None:
            _close_worker(self._iso)

    def cleanup_uploads(self) -> None:
        if self.parent_upload_path is not None:
            _discard_upload(self.parent_upload_path)
            self.parent_upload_path = None


_SESSION = WebSession()
_SESSION_LOCK = threading.RLock()
_EXPORT_JOBS = ExportJobs()
_SPACE_GROUPS = [{"number": i, "symbol": hm_symbol(i), "schoenflies": schoenflies_symbol(i)} for i in range(1, 231)]


def _close_worker(worker) -> None:
    try:
        worker.close()
    except Exception:
        logging.getLogger(__name__).warning("Could not close calculation worker", exc_info=True)


class StaleContextError(RuntimeError):
    """A browser mutation was based on an older shared-session snapshot."""


def _assert_current_revision(value) -> None:
    if value is None or value == "":
        return
    expected = nonnegative_integer(value, "revision", text=isinstance(value, str))
    if expected != _SESSION.revision:
        raise StaleContextError(
            f"Stale context: this tab used revision {expected}, but the current session is revision {_SESSION.revision}. "
            "Its cached results were discarded; retry from the current state."
        )


def _space_groups() -> list[dict]:
    return _SPACE_GROUPS


def _state_summary(session: WebSession) -> dict:
    iso = session.iso
    summary = {
        "revision": session.revision,
        "structure": None,
        "subgroups": len(iso.subgroups),
        "modes": list(iso.mode_displacements.keys()) + list(iso.mode_occupancies.keys()),
        "distorted_atoms": len(iso.distorted_structure) if iso.distorted_structure else None,
        "distortion_types": session.distortion_types,
        "distortion_scope": session.distortion_scope,
        "species": iso.species(),
    }
    if iso.structure is not None:
        lat = iso.structure.lattice
        sg_n = iso.symmetry_info["space_group_number"]
        summary["structure"] = {
            "parent_setting_status": (iso.symmetry_info.get("parent_orbit_standardization") or {}).get("status"),
            "space_group_number": sg_n,
            "space_group_symbol": iso.symmetry_info["space_group_symbol"],
            "space_group_schoenflies": schoenflies_symbol(sg_n),
            "atoms": len(iso.structure),
            "preferences": iso.space_group_preferences(),
            "lattice": {k: round(float(getattr(lat, k)), 5) for k in ("a", "b", "c", "alpha", "beta", "gamma")},
            "wyckoff": [
                {
                    "letter": s["wyckoff_letter"], "multiplicity": s["multiplicity"], "species": s["species"],
                    "coordinates": [round(float(x), 6) for x in iso.structure[s["representative_index"]].frac_coords],
                }
                for s in iso.symmetry_info["wyckoff_sites"]
            ],
            "wyckoff_display": iso.parent_wyckoff_display(),
        }
    return summary


def _subgroup_rows(subgroups) -> list[dict]:
    return [
        {
            "index": sg.index, "space_group_number": sg.space_group_number, "space_group_symbol": sg.space_group_symbol,
            "subgroup_index": sg.subgroup_index, "size": sg.size, "is_maximal": sg.is_maximal,
            "opd_symbol": sg.opd_symbol, "k_point_label": sg.k_point_label, "irrep_label": sg.irrep_label,
            "basis_vectors": sg.basis_vectors, "origin": sg.origin, "k_parameters": list(sg.k_parameters or []),
            "mode_identity_status": sg.mode_identity_status,
            "mode_identity_warning": "; ".join(r for f in sg.mode_identity_failures if (r := str(getattr(f, "reason", "") or ""))),
            "selectable": sg.mode_identity_status != "unresolved",
        }
        for sg in subgroups
    ]


def _method1_rows(items) -> list[dict]:
    rows = []
    for item in items:
        sg, fields = item.subgroup, item.subgroup.official_fields()
        rows.append({
            "index": sg.index, "space_group_number": sg.space_group_number, "space_group_symbol": sg.space_group_symbol,
            "crystal_system": item.crystal_system, "is_maximal": item.is_maximal, "k_point_label": sg.k_point_label,
            "irrep_label": fields["irrep"], "opd_symbol": fields["opd"], "opd_dir_raw": fields["dir"],
            "size": fields["s"], "subgroup_index": fields["i"], "basis": fields["basis"],
            "origin": fields["origin"], "k_active": fields["k_active"], "opd_line": sg.opd_line(),
            "k_parameters": list(sg.k_parameters or []),
        })
    return rows


def _method3_rows(items) -> list[dict]:
    rows = []
    for item in items:
        sg, fields = item.subgroup, item.subgroup.official_fields()
        routes = item.routes if item.routes is not None else [sg]
        known = [
            {"k_point_label": r.k_point_label, "irrep_label": r.irrep_label, "opd_symbol": r.opd_symbol, "k_parameters": list(r.k_parameters or [])}
            for r in routes
        ]
        res = getattr(item, "route_resolution", "known_single_ir")
        rows.append({
            "index": sg.index, "space_group_number": sg.space_group_number, "space_group_symbol": sg.space_group_symbol,
            "subgroup_index": sg.subgroup_index, "size": sg.size, "is_maximal": sg.is_maximal,
            "opd_symbol": sg.opd_symbol, "k_point_label": sg.k_point_label, "irrep_label": sg.irrep_label,
            "point_group": item.point_group, "basis_vectors": sg.basis_vectors, "origin": sg.origin,
            "basis_display": fields["basis"], "origin_display": fields["origin"],
            "k_parameters": list(sg.k_parameters or []), "known_routes": known, "known_route_count": len(known),
            "route_resolution": res, "selectable": bool(known) or res == "exact_fixed_space",
        })
    return rows


def _write_upload(filename: str, content: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", Path(filename).name) or "upload.cif"
    upload_dir = get_config().temp_dir / "web_uploads"
    upload_dir.mkdir(parents=True, exist_ok=True)
    path = upload_dir / f"{uuid.uuid4().hex}-{safe}"
    try:
        path.write_text(content, encoding="utf-8")
    except BaseException:
        try:
            _discard_upload(path)
        except OSError:
            logging.getLogger(__name__).warning("Could not remove interrupted upload", exc_info=True)
        raise
    return str(path)


def _discard_upload(path: str | Path) -> None:
    p = Path(path)
    with contextlib.suppress(FileNotFoundError):
        p.unlink()
    with contextlib.suppress(FileNotFoundError, OSError):
        p.parent.rmdir()


def _api_load_cif(session: WebSession, data: dict) -> dict:
    content = data.get("content", "")
    if not content.strip():
        raise ValueError("CIF 内容为空 / CIF content is empty")
    path = _write_upload(data.get("filename", "upload.cif"), content)
    session.parent_upload_path = Path(path)
    session.iso.load_structure(path)
    session.iso.set_distortion_scope(session.distortion_scope)
    session.iso.set_distortion_types(session.distortion_types)
    session.method1, session.method2, session.method3, session.method2_subgroups = [], None, [], []
    return {}


def _api_set_types(session: WebSession, data: dict) -> dict:
    session.distortion_types = list(data["types"])
    if (scope := data.get("scope")) is not None:
        session.iso.set_distortion_scope(scope)
    session.iso.set_distortion_types(session.distortion_types)
    session.distortion_scope = copy.deepcopy(session.iso.distortion_scope)
    session.method1, session.method2, session.method3, session.method2_subgroups = [], None, [], []
    session.iso.set_subgroup_candidates([])
    session.iso.clear_selected_modes()
    return {}


def _api_method1(session: WebSession, data: dict) -> dict:
    lattice = data.get("lattice")
    if lattice is not None:
        lattice = session.iso.lattice_in_conventional_frame(lattice, data.get("frame", "conventional"))
    result = session.iso.search_method_1(
        distortion_types=data.get("distortion_types", session.distortion_types),
        crystal_system=data.get("crystal_system") or None,
        subgroup_space_group=data.get("subgroup_space_group") or None,
        lattice=lattice,
        lattice_kind=data.get("lattice_kind", "conventional"),
        maximal_subgroup_only=bool(data.get("maximal_subgroup_only", False)),
    )
    session.method1 = result
    return {"candidates": _method1_rows(result)}


def _api_subgroups(session: WebSession, data: dict) -> dict:
    gen = bool(data.get("generate", False))
    if groups := data.get("kpoints"):
        subs = session.iso.list_subgroups_at_kpoint(groups[0]["k"], k_parameters=groups[0].get("params"), generate_if_missing=gen)
    elif data.get("ir"):
        subs = session.iso.list_subgroups_at(data["k"], data["ir"], k_parameters=data.get("params"), opd_symbol=data.get("opd"), generate_if_missing=gen)
    else:
        subs = session.iso.list_subgroups_at_kpoint(data["k"], k_parameters=data.get("params"), generate_if_missing=gen)
    session.iso.set_subgroup_candidates(subs)
    session.method2_subgroups = list(subs)
    session.method2 = None
    session.iso.clear_selected_modes()
    return {"subgroups": _subgroup_rows(subs)}


def _api_method2(session: WebSession, data: dict) -> dict:
    idx, iso, source = data["subgroup_idx"], session.iso, data.get("source")
    if source == "method1":
        if not session.method1:
            raise ValueError("Method 1 candidate table is not available")
        candidates = [item.subgroup for item in session.method1]
    elif source == "method3":
        if not session.method3:
            raise ValueError("Method 3 candidate table is not available")
        sel = next((it for it in session.method3 if int(it.subgroup.index) == idx), None)
        if sel is not None and sel.routes == [] and getattr(sel, "route_resolution", "") != "exact_fixed_space":
            raise ValueError("This affine embedding has no resolved single-IR or coupled-IR second-stage route; mode calculation is not implemented for it")
        candidates = [item.subgroup for item in session.method3]
    elif source == "subgroups":
        if not session.method2_subgroups:
            raise ValueError("Method 2 subgroup table is not available")
        candidates = list(session.method2_subgroups)
    elif source in (None, ""):
        candidates = list(session.method2_subgroups) or None
    else:
        raise ValueError(f"Unknown Method 2 candidate source: {source}")

    iso.set_distortion_scope(session.distortion_scope)
    iso.set_distortion_types(session.distortion_types)
    result = iso.search_method_2(
        subgroup_idx=idx, distortion_type=data.get("distortion_type", session.distortion_types),
        number_of_independent_modulations=data["nmod"], number_of_superposed_irreps=data.get("nsup", 1),
        candidates=candidates,
    )
    session.method2 = result
    modes = []
    for m in result.modes:
        key = str(getattr(m, "amplitude_key", "") or m.irrep_label)
        ident = getattr(m, "mode_identity", None)
        modes.append({
            "irrep_label": key, "pretty_label": iso._mode_label_overrides.get(key, "") or m.irrep_label,
            "opd_symbol": m.opd_symbol, "mode_type": m.mode_type,
            "wyckoff_sites": sorted({b.wyckoff_letter for b in m.bush_modes}), "n_representatives": len(m.bush_modes),
            "site_irrep": getattr(m, "site_irrep", "") or "", "k_coords": getattr(m, "k_coords_label", "") or "",
            "identity_status": getattr(ident, "status", "unresolved"), "identity_reason": getattr(ident, "reason", "") or "",
        })
    for label, entry in iso.mode_occupancies.items():
        om = entry["mode"]
        modes.append({
            "irrep_label": label, "opd_symbol": om.irrep_label or "", "mode_type": "occupational",
            "wyckoff_sites": [om.wyckoff_letter], "n_representatives": int(np.count_nonzero(om.pattern)),
            "validated": entry["validated"], "note": entry["note"],
        })
    meta = getattr(result, "metadata", None) or {}
    id_fails = list(meta.get("mode_identity_failures") or [])
    return {
        "modes": modes, "export_ready": bool(meta.get("export_ready", True)),
        "mode_identity_status": meta.get("mode_identity_status", "not_applicable"),
        "mode_identity_failures": id_fails,
        "export_warning": (
            "This candidate has a numerical mode basis, but its ISO microscopic identity is unresolved "
            "and authoritative subgroup files cannot be exported. "
            + "; ".join(str(f.get("reason") or "identity unresolved") for f in id_fails)
        ) if id_fails else "",
    }


def _api_method3(session: WebSession, data: dict) -> dict:
    result = session.iso.search_method_3(
        distortion_types=data.get("distortion_types", session.distortion_types),
        point_group=data.get("point_group") or None,
        space_group_type=data.get("space_group_type") or None,
        supercell_basis=data.get("supercell_basis"),
        direct_sublattice_centering=data.get("direct_sublattice_centering") or None,
        lattice_type=data.get("lattice_type", "direct"),
        generate_if_missing=bool(data.get("generate", False)),
    )
    session.method3 = result
    return {"candidates": _method3_rows(result)}


def _api_method4(session: WebSession, data: dict) -> dict:
    content = data.get("content", "")
    if not content.strip():
        raise ValueError("Daughter CIF 内容为空 / daughter CIF content is empty")
    expected_nmod = validate_modulation_count(nonnegative_integer(data["nmod"], "nmod")) if "nmod" in data else None
    path = _write_upload(data.get("filename", "daughter.cif"), content)
    try:
        res = session.iso.search_method_4(
            distorted_cif_path=path, atom_matching_method=data.get("atom_matching_method", "nearest-site"),
            robust_distance_threshold=float(data.get("robust_distance_threshold", 0.25)),
            provided_origin_shift=data.get("provided_origin_shift"), number_of_independent_modulations=expected_nmod,
        )
    finally:
        _discard_upload(path)
    ranked = sorted(res.amplitudes.items(), key=lambda kv: abs(kv[1]), reverse=True)
    return {
        "amplitudes": {k: float(v) for k, v in ranked},
        "parent_cell_amplitudes": {k: float(res.parent_cell_amplitudes[k]) for k, _ in ranked},
        "raw_coefficients": {k: float(res.raw_coefficients[k]) for k, _ in ranked},
        "mode_normfactors": {k: float(res.mode_normfactors[k]) for k, _ in ranked},
        "strain_mode_amplitudes": dict(res.strain_mode_amplitudes),
        "strain_modes": list(res.strain_modes),
        "strain_raw_coordinate_sum_parent_basis": dict(res.strain_raw_coordinate_sum_parent_basis) if res.strain_raw_coordinate_sum_parent_basis is not None else None,
        "strain_applied_engineering_q_parent_basis": dict(res.strain_applied_engineering_q_parent_basis),
        "strain_tensor_parent_basis": res.strain_tensor_parent_basis,
        "strain_multiplier_parent_basis": res.strain_multiplier_parent_basis,
        "strain_voigt_engineering": dict(res.strain_applied_engineering_q_parent_basis),
        "strain_tensor": res.strain_tensor_parent_basis,
        "rms_residual": res.rms_residual, "max_abs_residual": res.max_abs_residual, "metadata": res.metadata,
    }


def _api_isotropy_cache_list(session: WebSession) -> dict:
    entries = session.iso.list_isotropy_cache()
    return {"entries": [e.to_dict() for e in entries], "count": len(entries)}


def _api_isotropy_cache_delete(session: WebSession, data: dict) -> dict:
    names = data.get("names") or []
    if not isinstance(names, list):
        raise ValueError("names must be a list of cache file names")
    return {**session.iso.delete_isotropy_cache([str(n) for n in names]), **_api_isotropy_cache_list(session)}


def _subgroups_for_method(session: WebSession, method: int) -> list:
    if method == 1:
        return [item.subgroup for item in session.method1]
    if method == 3:
        return [item.subgroup for item in session.method3]
    return list(session.method2_subgroups)


@dataclass(frozen=True)
class RuntimeSettings:
    web_port: int
    web_idle_timeout: float


@dataclass(frozen=True)
class Download:
    filename: str
    body: bytes
    export_status: dict | None = None


class ExportFailedError(RuntimeError):
    """The selected export worker failed after its input was accepted."""


def runtime_settings() -> RuntimeSettings:
    cfg = get_config()
    return RuntimeSettings(cfg.web_port, cfg.web_idle_timeout)


def state_summary() -> dict:
    with _SESSION_LOCK:
        return copy.deepcopy(_state_summary(_SESSION))


def messages() -> dict:
    return copy.deepcopy(MESSAGES)


def space_groups() -> list[dict]:
    return copy.deepcopy(_SPACE_GROUPS)


def export_progress_snapshot() -> dict:
    return _EXPORT_JOBS.snapshot()


def cancel_export(job_id: str | None = None) -> bool:
    return _EXPORT_JOBS.cancel(job_id)


def reset_export_progress() -> None:
    _EXPORT_JOBS.reset()


def cleanup_uploads() -> None:
    with _SESSION_LOCK:
        _SESSION.cleanup_uploads()


def close_session() -> None:
    global _SESSION
    with _SESSION_LOCK:
        prev = _SESSION
        _SESSION = WebSession()
        try:
            prev.cleanup_uploads()
        finally:
            prev.close()


def _api_kpoints(session: WebSession, _data: dict) -> dict:
    return {"kpoints": [{"label": kp.label, "coordinates": kp.coordinates, "parameters": kp.parameters, "is_special": kp.is_special, "kovalev": kp.kovalev} for kp in session.iso.list_k_points()]}


def _api_irreps(session: WebSession, data: dict) -> dict:
    return {"irreps": [{"label": ir.label, "dimension": ir.dimension, "active": ir.active} for ir in session.iso.list_irreps(data.get("k", ""), data.get("params"))]}


def _api_method1_options(session: WebSession, _data: dict) -> dict:
    return {"options": session.iso.method1_options()}


class _ActionPolicy(Enum):
    LIVE = "live"
    TRANSACTION = "transaction"
    REPLACE_PARENT = "replace_parent"


@dataclass(frozen=True)
class _ActionSpec:
    handler: Callable[[WebSession, dict], dict]
    policy: _ActionPolicy

    def __post_init__(self) -> None:
        if not callable(self.handler):
            raise TypeError("ActionSpec handler must be callable")
        if not isinstance(self.policy, _ActionPolicy):
            raise TypeError("ActionSpec requires an explicit supported action policy")


_ACTIONS = {
    "load_cif": _ActionSpec(_api_load_cif, _ActionPolicy.REPLACE_PARENT),
    "set_types": _ActionSpec(_api_set_types, _ActionPolicy.TRANSACTION),
    "method1": _ActionSpec(_api_method1, _ActionPolicy.TRANSACTION),
    "subgroups": _ActionSpec(_api_subgroups, _ActionPolicy.TRANSACTION),
    "method2": _ActionSpec(_api_method2, _ActionPolicy.TRANSACTION),
    "method3": _ActionSpec(_api_method3, _ActionPolicy.TRANSACTION),
    "method4": _ActionSpec(_api_method4, _ActionPolicy.TRANSACTION),
    "isotropy_cache": _ActionSpec(lambda session, _data: _api_isotropy_cache_list(session), _ActionPolicy.LIVE),
    "isotropy_cache/delete": _ActionSpec(_api_isotropy_cache_delete, _ActionPolicy.LIVE),
    "kpoints": _ActionSpec(_api_kpoints, _ActionPolicy.LIVE),
    "irreps": _ActionSpec(_api_irreps, _ActionPolicy.LIVE),
    "method1_options": _ActionSpec(_api_method1_options, _ActionPolicy.LIVE),
}


def execute(action: str, data: dict | None = None, *, revision=None) -> dict:
    global _SESSION
    if action not in _ACTIONS:
        raise ValueError(f"Unknown action: {action}")
    spec = _ACTIONS[action]
    if not isinstance(spec, _ActionSpec):
        raise TypeError(f"Action {action!r} requires an ActionSpec with an explicit policy")
    values = action_input(action, data)
    if action in ("subgroups", "method2"):
        _require_single_method2_component(values)
    with _SESSION_LOCK:
        if spec.policy is not _ActionPolicy.REPLACE_PARENT:
            _assert_current_revision(revision)
        if spec.policy is _ActionPolicy.LIVE:
            result = spec.handler(_SESSION, values) or {}
            result["revision"] = _SESSION.revision
            result.setdefault("ok", True)
            result = response_data(result)
        else:
            prev = _SESSION
            staged = prev.stage(replace_parent=spec.policy is _ActionPolicy.REPLACE_PARENT)
            try:
                result = spec.handler(staged, values) or {}
                staged.revision = prev.revision + 1
                result["revision"] = staged.revision
                result["state"] = _state_summary(staged)
                result.setdefault("ok", True)
                result = response_data(result)
            except BaseException:
                try:
                    if staged.parent_upload_path != prev.parent_upload_path:
                        staged.cleanup_uploads()
                except OSError:
                    logging.getLogger(__name__).warning("Could not remove failed parent upload", exc_info=True)
                finally:
                    staged.close()
                raise
            _SESSION = staged
            prev.close()
            if prev.parent_upload_path != staged.parent_upload_path:
                try:
                    prev.cleanup_uploads()
                except OSError:
                    logging.getLogger(__name__).warning("Could not remove superseded parent upload", exc_info=True)
    result.setdefault("ok", True)
    return result


def read_download(filename: str) -> Download:
    output_root = get_config().output_dir.resolve()
    path = (output_root / filename).resolve()
    if not path.is_relative_to(output_root):
        raise PermissionError("invalid file")
    with _SESSION_LOCK:
        if not path.is_file():
            raise FileNotFoundError("file not found")
        return Download(path.name, path.read_bytes())


def export_archive(values: dict[str, list[str]]) -> Download:
    req_rev = query_value(values, "revision")
    method = parse_export_method(query_value(values, "method", "2"))
    formats = parse_export_formats(query_value(values, "formats", "cif,isoviz,modes,topas"))
    if method == 2:
        _require_single_method2_component({"nsup": nonnegative_integer(query_value(values, "nsup", "1"), "nsup", text=True)})
    export_nmod = validate_modulation_count(nonnegative_integer(query_value(values, "nmod", "0"), "nmod", text=True))
    job_id = export_job_id(query_value(values, "job_id"))
    compute = query_value(values, "compute_modes", "1").lower()
    if compute not in ("0", "false", "no", "1", "true", "yes"):
        raise ValueError("compute_modes must be 0/1, false/true or no/yes")
    compute_missing = any(fmt != "cif" for fmt in formats) and compute in ("1", "true", "yes")
    indices_raw = query_value(values, "indices")
    wanted = None if indices_raw is None else {nonnegative_integer(x.strip(), "indices", text=True) for x in indices_raw.split(",")}

    worker = job = None
    try:
        with _SESSION_LOCK:
            _assert_current_revision(req_rev)
            live_iso = _SESSION.iso
            if live_iso.structure is None:
                raise FileNotFoundError("load a parent CIF first")
            subgroups = _subgroups_for_method(_SESSION, method)
            counts = Counter(sg.index for sg in subgroups)
            if wanted is not None:
                if missing := wanted - counts.keys():
                    raise ValueError(f"Subgroup indices not found in Method {method} candidate pool: " + ", ".join(str(i) for i in sorted(missing)))
                subgroups = [sg for sg in subgroups if sg.index in wanted]
            if ambiguous := [i for i, c in counts.items() if c > 1 and (wanted is None or i in wanted)]:
                raise ValueError(f"Ambiguous subgroup indices in Method {method} candidate pool: " + ", ".join(str(i) for i in sorted(ambiguous)))
            if not subgroups:
                raise FileNotFoundError(f"no Method {method} subgroups; run that Method first")
            job = _EXPORT_JOBS.start(job_id, revision=_SESSION.revision, method=method, total=len(subgroups))
            worker = live_iso.snapshot_for_export()
            subgroups = copy.deepcopy(subgroups)
        body = worker.export_subgroups_zip(
            formats=formats, subgroups=subgroups, compute_missing_modes=compute_missing, wrapping=None,
            export_method=method, number_of_independent_modulations=export_nmod,
            progress_callback=lambda u: _EXPORT_JOBS.update(job, u), cancel_check=job.cancellation.is_set,
        )
        _close_worker(worker)
        worker = None
        status = _EXPORT_JOBS.finish(job)
        job = None
        return Download(f"isodistort_method{method}.zip", body, export_status=status)
    except BaseException as exc:
        if job is not None:
            _EXPORT_JOBS.finish(job, error=str(exc))
            if isinstance(exc, Exception):
                raise ExportFailedError(str(exc)) from exc
        raise
    finally:
        if worker is not None:
            _close_worker(worker)
