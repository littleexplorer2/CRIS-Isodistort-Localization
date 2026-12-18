"""Method 3 query, result and solver contract."""
from __future__ import annotations

import copy
import re
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from heapq import merge

from pymatgen.core import Structure
from pymatgen.symmetry.groups import SpaceGroup

from backend.method3.coupled_routes import (
    CoupledRouteCandidate,
    CoupledRouteWitness,
    resolve_coupled_route_witness,
)
from backend.method3.inverse_landau_adapter import (
    EmbeddingFeasibilityDiagnostic,
    diagnose_embeddings_feasibility,
    stable_embedding_id,
)
from backend.models.phase_path import normalize_distortion_types
from backend.tables.kpoints_official import KPOINT_OFFICIAL, official_kparams_to_iso
from backend.utils.affine_embeddings import (
    AffineEmbedding,
    ParentAffineGroup,
    affine_equivalence,
    embedding_from_identity,
    enumerate_target_affine_embeddings,
    parent_affine_group,
    standardized_embedding_identity,
)
from backend.utils.config_loader import get_config
from backend.utils.lattice import (
    as_fraction,
    centering_primitive_matrix,
    determinant,
    identity_matrix,
    inverse,
    is_sublattice,
    mat_vec as _matrix_vector,
    matrix_key,
    multiply,
    rational_matrix,
    same_lattice,
    same_lattice_in_point_group_orbit,
    transpose,
)
from backend.utils.opd_format import _centering_letter, format_k_active
from backend.utils.text_parser import parse_affine_k_component as _parse_affine_k_component
from backend.wrappers import IsoWrapper, KPointInfo, SubgroupInfo


def _parse_basis_rows(rows: Sequence[Sequence[str | int | float | Fraction]]) -> list[list[Fraction]]:
    return [list(row) for row in rational_matrix(rows)]


def _validate_centering(value: str | None) -> str:
    if value is None or str(value).strip() == "":
        return "d"
    text = str(value).strip()
    if text.lower() in ("d", "default"):
        return "d"
    if (letter := text.upper()) in {"P", "A", "B", "C", "I", "F", "R"}:
        return letter
    raise ValueError(f"Unknown Method 3 centering: {value!r}")


def _selected_primitive_lattice(parent_sg: int, query: Method3Query, basis: Sequence[Sequence[float]], *, parent_primitive=None, standard_basis=None):
    centering = _validate_centering(query.direct_sublattice_centering)
    if centering == "d":
        centering = _centering_letter(query.space_group_type) if query.space_group_type is not None else "P"
    sel_std = multiply(centering_primitive_matrix(centering), rational_matrix(basis))
    selected = multiply(sel_std, identity_matrix() if standard_basis is None else rational_matrix(standard_basis))
    parent = rational_matrix(parent_primitive) if parent_primitive is not None else centering_primitive_matrix(_centering_letter(parent_sg))
    if not is_sublattice(selected, parent):
        raise ValueError(
            "Basis vectors must be lattice vectors of the parent. "
            "The selected centering and basis do not define a parent-lattice sublattice."
        )
    return selected, parent


def _subgroup_primitive_lattice(subgroup: SubgroupInfo, standard_basis=None):
    m = re.match(r"([PABCIFR])", str(subgroup.space_group_symbol or "").strip(), flags=re.IGNORECASE)
    centering = m.group(1).upper() if m else _centering_letter(subgroup.space_group_number)
    prim_std = multiply(centering_primitive_matrix(centering), rational_matrix(subgroup.basis_vectors or identity_matrix()))
    return multiply(prim_std, identity_matrix() if standard_basis is None else rational_matrix(standard_basis))


def _fraction_str(value: Fraction) -> str:
    v = Fraction(value)
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"


def _eval_simple_k_component(comp: str, param_name: str, param_val: Fraction) -> Fraction | None:
    affine = _parse_affine_k_component(comp, param_name)
    return None if affine is None else affine[0] * Fraction(param_val) + affine[1]


def _kvec_from_template(coords: Sequence[str], param_name: str, param_val: Fraction) -> tuple[Fraction, Fraction, Fraction] | None:
    comps = [_eval_simple_k_component(c, param_name, param_val) for c in coords]
    if len(comps) != 3 or any(v is None for v in comps):
        return None
    return comps[0], comps[1], comps[2]  # type: ignore[return-value]


def _parent_standard_basis(parent: ParentAffineGroup | None):
    return identity_matrix() if (parent is None or parent.standard_basis is None) else parent.standard_basis


def _standard_k_to_parent(vector: Sequence[Fraction], standard_basis) -> tuple[Fraction, Fraction, Fraction]:
    return _matrix_vector(inverse(rational_matrix(standard_basis)), vector)


def _subgroup_identity_in_parent_axes(subgroup: SubgroupInfo, parent: ParentAffineGroup) -> dict[str, object]:
    sb = _parent_standard_basis(parent)
    std_orig = tuple(as_fraction(v) for v in (subgroup.origin or [0, 0, 0]))
    if len(std_orig) != 3:
        raise ValueError("embedding origin must contain three coordinates")
    up_orig = tuple(a + b for a, b in zip(_matrix_vector(transpose(sb), std_orig), parent.standard_origin, strict=True))
    return {
        "space_group_number": int(subgroup.space_group_number),
        "symbol": str(subgroup.space_group_symbol),
        "basis": multiply(rational_matrix(subgroup.basis_vectors or identity_matrix()), sb),
        "origin": up_orig,
    }


def _embedding_identity_in_standard_axes(identity: dict[str, object], parent: ParentAffineGroup) -> dict[str, object]:
    sb = _parent_standard_basis(parent)
    up_orig = tuple(as_fraction(v) for v in identity["origin"])  # type: ignore[union-attr]
    if len(up_orig) != 3:
        raise ValueError("embedding origin must contain three coordinates")
    rel_orig = tuple(up_orig[i] - parent.standard_origin[i] for i in range(3))
    return {
        **identity,
        "basis": multiply(rational_matrix(identity["basis"]), inverse(sb)),  # type: ignore[arg-type]
        "origin": _matrix_vector(inverse(transpose(sb)), rel_orig),
    }


def _affine_k_star_arms(slopes: Sequence[Fraction], offsets: Sequence[Fraction], parent_rotations) -> list[tuple[tuple[Fraction, Fraction, Fraction], tuple[Fraction, Fraction, Fraction]]]:
    base = ((slopes[0], slopes[1], slopes[2]), (offsets[0], offsets[1], offsets[2]))
    arms, seen = [base], {base}
    for raw in parent_rotations or ():
        rrot = transpose(inverse(rational_matrix(raw)))
        arm = (_matrix_vector(rrot, base[0]), _matrix_vector(rrot, base[1]))
        if arm not in seen:
            seen.add(arm)
            arms.append(arm)
    return arms


def _reciprocal_star_vectors(vector: Sequence[Fraction], parent_rotations) -> set[tuple[Fraction, Fraction, Fraction]]:
    zero = (Fraction(0), Fraction(0), Fraction(0))
    return {arm_v for _, arm_v in _affine_k_star_arms(zero, vector, parent_rotations)}


def _special_k_vector(parent_sg: int, kp: KPointInfo):
    override = KPOINT_OFFICIAL.get(int(parent_sg), {}).get(kp.label.strip())
    if override is not None:
        _, coords, params = override
        if params:
            return None
    else:
        if not kp.is_special:
            return None
        coords = list(kp.coordinates or [])
    if len(coords) != 3:
        return None
    try:
        return tuple(as_fraction(v) for v in coords)
    except (ValueError, ZeroDivisionError):
        return None


def _special_k_star_vectors(parent_sg: int, kpoints: Sequence[KPointInfo], parent_rotations, standard_basis=None) -> set[tuple[Fraction, Fraction, Fraction]]:
    keys: set[tuple[Fraction, Fraction, Fraction]] = {(Fraction(0), Fraction(0), Fraction(0))}
    for kp in kpoints:
        vec = _special_k_vector(parent_sg, kp)
        if vec is not None:
            if standard_basis is not None:
                vec = _standard_k_to_parent(vec, standard_basis)
            keys.update(_reciprocal_star_vectors(vec, parent_rotations))
    return keys


def _reciprocal_vectors_equivalent(left: Sequence[Fraction], right: Sequence[Fraction], parent_primitive) -> bool:
    delta = tuple(left[i] - right[i] for i in range(3))
    return all(v.denominator == 1 for v in _matrix_vector(parent_primitive, delta))


def _is_special_k_equivalent(vector: Sequence[Fraction], special_star_vectors, parent_primitive, parent_rotations) -> bool:
    return any(
        _reciprocal_vectors_equivalent(arm, sp, parent_primitive)
        for arm in _reciprocal_star_vectors(vector, parent_rotations)
        for sp in special_star_vectors
    )


def _same_reciprocal_k_star(left: Sequence[Fraction], right: Sequence[Fraction], parent_primitive, parent_rotations) -> bool:
    return any(_reciprocal_vectors_equivalent(arm, right, parent_primitive) for arm in _reciprocal_star_vectors(left, parent_rotations))


def _ceil_fraction(value: Fraction) -> int:
    return -((-value.numerator) // value.denominator)


def _iter_line_congruence_solutions(translations, slopes: Sequence[Fraction], offsets: Sequence[Fraction]):
    mat = rational_matrix(translations)
    eqs = list(zip(_matrix_vector(mat, slopes), _matrix_vector(mat, offsets), strict=True))
    if any(s == 0 and o.denominator != 1 for s, o in eqs):
        return
    finite = [(s, o) for s, o in eqs if s != 0]
    if not finite:
        return

    def _root_count(eq: tuple[Fraction, Fraction]) -> int:
        s, o = eq
        if s > 0:
            return max(0, _ceil_fraction(o + s) - _ceil_fraction(o))
        return max(0, o.numerator // o.denominator - ((o + s).numerator // (o + s).denominator))

    ss, so = min(finite, key=_root_count)
    ints = (
        range(_ceil_fraction(so), _ceil_fraction(so + ss))
        if ss > 0
        else range(so.numerator // so.denominator, (so + ss).numerator // (so + ss).denominator, -1)
    )
    for n in ints:
        val = (Fraction(n) - so) / ss
        if 0 <= val < 1 and all((s * val + o).denominator == 1 for s, o in eqs):
            yield val


def _iter_commensurate_line_parameters(translations, coords: Sequence[str], param_name: str, parent_rotations=None, standard_basis=None):
    parsed = [_parse_affine_k_component(c, param_name) for c in coords]
    if len(parsed) != 3 or any(p is None for p in parsed):
        return
    slopes = tuple(p[0] for p in parsed if p is not None)
    offsets = tuple(p[1] for p in parsed if p is not None)
    if standard_basis is not None:
        slopes, offsets = _standard_k_to_parent(slopes, standard_basis), _standard_k_to_parent(offsets, standard_basis)
    arm_sols = (_iter_line_congruence_solutions(translations, s, o) for s, o in _affine_k_star_arms(slopes, offsets, parent_rotations))
    prev: Fraction | None = None
    for val in merge(*arm_sols):
        if val != prev:
            yield val
            prev = val


def _commensurate_line_parameters(translations, coords: Sequence[str], param_name: str, parent_rotations=None, standard_basis=None) -> list[Fraction]:
    return list(_iter_commensurate_line_parameters(translations, coords, param_name, parent_rotations, standard_basis))


def _line_kpoint_template(parent_sg: int, kp: KPointInfo) -> tuple[list[str], str] | None:
    override = KPOINT_OFFICIAL.get(int(parent_sg), {}).get(kp.label.strip())
    if override is not None:
        _, coords, params = override
        return ([str(c) for c in coords], str(params[0])) if len(params) == 1 else None
    coords = [str(c) for c in (kp.coordinates or [])]
    params = sorted({n for c in coords for n in re.findall(r"[A-Za-z][A-Za-z0-9_]*", c)})
    return (coords, params[0]) if len(params) == 1 else None


def _space_group_to_point_group(space_group_number: int) -> str:
    try:
        return SpaceGroup.from_int_number(space_group_number).point_group
    except (ValueError, KeyError, TypeError):
        return ""


def _same_method3_route(left: SubgroupInfo, right: SubgroupInfo, parent_primitive, parent_rotations, standard_basis=None) -> bool:
    if (left.irrep_label, left.opd_symbol) != (right.irrep_label, right.opd_symbol):
        return False
    if (left.k_point_label, tuple(left.k_parameters or [])) == (right.k_point_label, tuple(right.k_parameters or [])):
        return True
    try:
        lv = tuple(as_fraction(v) for v in (left.k_coordinates or []))
        rv = tuple(as_fraction(v) for v in (right.k_coordinates or []))
    except (TypeError, ValueError, ZeroDivisionError):
        return False
    if len(lv) != 3 or len(rv) != 3:
        return False
    if standard_basis is not None:
        lv, rv = _standard_k_to_parent(lv, standard_basis), _standard_k_to_parent(rv, standard_basis)
    return _same_reciprocal_k_star(lv, rv, parent_primitive, parent_rotations)


@dataclass
class Method3Query:
    """Method 3: search over arbitrary k for point/space group + supercell."""

    distortion_types: str | Sequence[str] | None = None
    point_group: str | None = None
    space_group_type: int | None = None
    supercell_basis: Sequence[Sequence[str | int | float]] | None = None
    direct_sublattice_centering: str | None = None
    lattice_type: str = "direct"
    parent_rotations: Sequence[Sequence[Sequence[float]]] | None = None
    parent_structure: Structure | None = None
    symmetry_tolerance: float | None = None
    symmetry_angle_tolerance_degrees: float | None = None
    affine_exact_tolerance: float | None = None
    fractional_coordinate_tolerance: float | None = None
    include_affine_only_diagnostics: bool = False
    resolve_coupled_routes: bool = False
    displacive_species: Sequence[str] | None = None
    generate_if_missing: bool = False


@dataclass
class Method3ResultItem:
    """One affine subgroup embedding plus the single-IR routes known locally."""

    subgroup: SubgroupInfo
    point_group: str
    basis: list[list[float]]
    routes: list[SubgroupInfo] | None = None
    affine_embedding: AffineEmbedding | None = None
    coupled_witness: CoupledRouteWitness | None = None
    feasibility_status: str | None = None
    fixed_space_dimension: int | None = None
    conjugacy_class: int | None = None  # local to one search, absent for unverified/diagnostic rows

    @property
    def route_resolution(self) -> str:
        return self.subgroup.method3_route_resolution

    @property
    def embedding_id(self) -> str | None:
        return self.subgroup.method3_embedding_id


def distinct_method3_products(items: Sequence[Method3ResultItem]) -> list[Method3ResultItem]:
    """Keep distinct active routes with their own verified bases and origins."""
    seen, selected = set(), []
    for item in items:
        index = getattr(item, "conjugacy_class", None)
        if index is not None:
            routes = item.routes or (item.coupled_witness.components if item.coupled_witness else ())
            signatures = frozenset(
                (r.irrep_label, r.k_point_label, tuple(map(str, r.k_parameters or ())),
                 tuple(map(str, r.k_coordinates or ())), r.opd_symbol, r.opd_dir_raw)
                for r in routes)
            key = index, item.route_resolution, signatures
            if key in seen:
                continue
            seen.add(key)
        item.subgroup.index = len(selected)
        selected.append(item)
    return selected


def _legacy_subgroup_key(sg: SubgroupInfo) -> tuple:
    orig_key = tuple((v.numerator, v.denominator) for v in (as_fraction(x) % 1 for x in (sg.origin or [0, 0, 0])))
    return int(sg.space_group_number), matrix_key(rational_matrix(sg.basis_vectors or identity_matrix())), orig_key


class Method3Solver:
    """Own Method 3 computation; application sessions compose Method services."""

    def __init__(self, iso_wrapper: IsoWrapper) -> None:
        self._iso = iso_wrapper
        self._method3_special_cache: dict[tuple[int, tuple[str, ...]], list[SubgroupInfo]] = {}

    def search(self, parent_sg: int, query: Method3Query) -> list[Method3ResultItem]:
        distortion_types = normalize_distortion_types(query.distortion_types)
        if not query.space_group_type and not query.point_group:
            raise ValueError("Method 3 requires a space-group type or point group")
        if str(query.lattice_type or "direct").lower() != "direct":
            raise ValueError("Method 3 reciprocal-space superlattices are not implemented")

        pg_filter = None if (query.point_group and query.space_group_type) else query.point_group
        basis = _parse_basis_rows(query.supercell_basis or [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        parent_model = None
        if query.parent_structure is not None:
            parent_model = parent_affine_group(query.parent_structure, query.symmetry_tolerance, query.symmetry_angle_tolerance_degrees)
            if parent_model.space_group_number != int(parent_sg):
                raise ValueError(
                    "Method 3 parent structure symmetry does not match parent_sg: "
                    f"detected {parent_model.space_group_number}, requested {parent_sg}"
                )
        standard_basis = _parent_standard_basis(parent_model)
        selected_primitive, parent_primitive = _selected_primitive_lattice(
            parent_sg, query, basis,
            parent_primitive=(parent_model.lattice if parent_model is not None else None),
            standard_basis=standard_basis,
        )

        special_key = (parent_sg, tuple(sorted(distortion_types)))
        if special_key not in self._method3_special_cache:
            self._method3_special_cache[special_key] = list(self._iso.enumerate_all_special_subgroups(parent_sg, distortion_types))
        subgroups = copy.deepcopy(self._method3_special_cache[special_key])

        relative = multiply(selected_primitive, inverse(parent_primitive))
        if abs(determinant(relative)) > 1:
            subgroups.extend(self._method3_parametric_subgroups(
                parent_sg, selected_primitive, parent_primitive, distortion_types,
                parent_rotations=query.parent_rotations, standard_basis=standard_basis,
                generate_if_missing=bool(query.generate_if_missing),
            ))

        expanded: list[tuple[SubgroupInfo, AffineEmbedding | None, bool]] = [
            (sg, None, False) for sg in subgroups
            if (not query.space_group_type or sg.space_group_number == query.space_group_type)
            and (not pg_filter or _space_group_to_point_group(sg.space_group_number) == pg_filter)
        ]

        if parent_model is not None and query.space_group_type and (query.resolve_coupled_routes or query.include_affine_only_diagnostics):
            parent_cart = query.parent_structure.lattice.matrix
            t_idx = int(abs(determinant(relative)))
            for emb in enumerate_target_affine_embeddings(parent_model, selected_primitive, int(query.space_group_type), parent_cart, symprec=query.affine_exact_tolerance):
                ident = standardized_embedding_identity(
                    emb, parent_model, parent_cart, int(query.space_group_type),
                    symprec=query.affine_exact_tolerance, fractional_tolerance=query.fractional_coordinate_tolerance,
                )
                if ident is None:
                    raise RuntimeError(
                        "Method 3 found an exact affine embedding but could not "
                        "recover an exactly verified conventional basis/origin; "
                        "the diagnostic result was not truncated"
                    )
                std_id = _embedding_identity_in_standard_axes(ident, parent_model)
                expanded.append((SubgroupInfo(
                    index=-1, space_group_number=int(query.space_group_type),
                    space_group_symbol=str(ident["symbol"]),
                    subgroup_index=(len(parent_model.operations) * t_idx) // len(emb.operations),
                    size=t_idx,
                    basis_vectors=[list(r) for r in std_id["basis"]],  # type: ignore[union-attr]
                    origin=list(std_id["origin"]),  # type: ignore[arg-type]
                    parent_sg=parent_sg,
                ), emb, True))

        matched: list[SubgroupInfo] = []
        embedding_routes: list[list[SubgroupInfo]] = []
        embedding_models: list[AffineEmbedding | None] = []
        legacy_keys: list[tuple] = []

        for sg, supplied_model, pure_affine in expanded:
            try:
                cand_prim = _subgroup_primitive_lattice(sg, standard_basis)
            except ValueError:
                continue
            if not same_lattice_in_point_group_orbit(cand_prim, selected_primitive, query.parent_rotations):
                continue
            model = supplied_model
            if model is None and parent_model is not None:
                try:
                    model = embedding_from_identity(_subgroup_identity_in_parent_axes(sg, parent_model), parent_model)
                except (ArithmeticError, KeyError, TypeError, ValueError):
                    model = None

            match_idx: int | None = None
            if model is not None and parent_model is not None:
                for idx, existing in enumerate(embedding_models):
                    if existing is not None and affine_equivalence(model, existing, parent_model, allow_parent_conjugacy=False) is not None:
                        match_idx = idx
                        break
            elif model is None:
                lkey = _legacy_subgroup_key(sg)
                match_idx = next((i for i, k in enumerate(legacy_keys) if k == lkey), None)

            if match_idx is None:
                match_idx = len(matched)
                matched.append(sg)
                embedding_routes.append([])
                embedding_models.append(model)
                legacy_keys.append(_legacy_subgroup_key(sg))
            elif not pure_affine and not embedding_routes[match_idx]:
                matched[match_idx] = sg
                legacy_keys[match_idx] = _legacy_subgroup_key(sg)
            routes = embedding_routes[match_idx]
            if not pure_affine and not any(_same_method3_route(item, sg, parent_primitive, query.parent_rotations, standard_basis) for item in routes):
                routes.append(sg)

        feasibility: dict[int, EmbeddingFeasibilityDiagnostic] = {}
        coupled_witnesses: dict[int, CoupledRouteWitness] = {}
        if parent_model is not None and query.space_group_type and (query.resolve_coupled_routes or query.include_affine_only_diagnostics):
            route_cands: list[CoupledRouteCandidate] = []
            for route in subgroups:
                try:
                    route_cands.append(CoupledRouteCandidate(route, embedding_from_identity(_subgroup_identity_in_parent_axes(route, parent_model), parent_model)))
                except (ArithmeticError, KeyError, TypeError, ValueError):
                    continue
            groups: list[list[int]] = []
            for idx, model in enumerate(embedding_models):
                if embedding_routes[idx] or model is None:
                    continue
                grp = next((g for g in groups if same_lattice(embedding_models[g[0]].lattice, model.lattice)), None)  # type: ignore[union-attr]
                (groups.append([idx]) if grp is None else grp.append(idx))

            cfg = get_config()
            for grp in groups:
                diags = diagnose_embeddings_feasibility(
                    parent_model, [embedding_models[i] for i in grp if embedding_models[i] is not None],  # type: ignore[misc]
                    query.parent_structure, distortion_types,
                    max_quotient_order=cfg.method3_max_quotient_order,
                    site_tolerance_angstrom=query.symmetry_tolerance,
                    displacive_species=query.displacive_species,
                )
                for idx, diag in zip(grp, diags, strict=True):
                    feasibility[idx] = diag
                    if diag.status == "embedding_feasible":
                        model = embedding_models[idx]
                        if model is None:
                            raise RuntimeError("Method 3 feasible embedding lost its exact affine model")
                        if witness := resolve_coupled_route_witness(
                            parent_model, model, route_cands,
                            max_quotient_order=cfg.method3_max_quotient_order,
                            max_intersection_states=cfg.method3_max_coupled_states,
                        ):
                            coupled_witnesses[idx] = witness

        result: list[Method3ResultItem] = []
        product_models: list[AffineEmbedding] = []
        for idx, sg in enumerate(matched):
            diag, witness, model = feasibility.get(idx), coupled_witnesses.get(idx), embedding_models[idx]
            if embedding_routes[idx]:
                res = "known_single_ir"
            elif witness is not None:
                res = "exact_fixed_space"
            elif diag is not None and diag.status == "embedding_infeasible":
                res = "affine_only_infeasible"
            else:
                res = "affine_only_unresolved_coupled_route"

            if res not in {"known_single_ir", "exact_fixed_space"} and not query.include_affine_only_diagnostics:
                continue
            conjugacy_class = None
            if not query.include_affine_only_diagnostics and model is not None and parent_model is not None:
                conjugacy_class = next((i for i, ex in enumerate(product_models)
                                        if affine_equivalence(model, ex, parent_model, allow_parent_conjugacy=True) is not None),
                                       len(product_models))
                if conjugacy_class == len(product_models):
                    product_models.append(model)
            sg.index = len(result)
            sg.method3_route_resolution = res
            sg.method3_embedding_id = (
                diag.embedding_id if diag is not None
                else (stable_embedding_id(parent_model, model) if parent_model is not None and model is not None else None)
            )
            fs = diag.fixed_space if diag is not None else None
            result.append(Method3ResultItem(
                subgroup=sg, point_group=_space_group_to_point_group(sg.space_group_number),
                basis=[list(r) for r in (sg.basis_vectors or [])], routes=embedding_routes[idx],
                affine_embedding=model, coupled_witness=witness, conjugacy_class=conjugacy_class,
                feasibility_status=(diag.status if diag is not None else None),
                fixed_space_dimension=(fs.fixed_dimension if fs is not None and hasattr(fs, "fixed_dimension") else None),
            ))
        return distinct_method3_products(result)

    def _method3_parametric_subgroups(
        self, parent_sg: int, selected_primitive, parent_primitive, distortion_types,
        parent_rotations=None, standard_basis=None, generate_if_missing: bool = False,
    ) -> list[SubgroupInfo]:
        relative = multiply(selected_primitive, inverse(parent_primitive))
        if any(v.denominator != 1 for r in relative for v in r):
            raise ValueError("Selected primitive lattice is not a parent-lattice sublattice")
        if abs(determinant(relative)) <= 1:
            return []

        cfg = get_config()
        p_limit, q_limit = cfg.method3_max_parametric_values, cfg.method3_max_backend_queries
        try:
            kpoints = self._iso.list_k_points(parent_sg)
        except Exception as exc:
            raise RuntimeError(f"Method 3 failed to list k points for parent SG {parent_sg}") from exc
        special_k = _special_k_star_vectors(parent_sg, kpoints, parent_rotations, standard_basis)

        searches: list[tuple[KPointInfo, list[str], list[str], tuple[Fraction, Fraction, Fraction]]] = []
        seen: set[tuple[str, tuple[str, ...]]] = set()
        seen_stars: list[tuple[Fraction, Fraction, Fraction]] = []
        for kp in kpoints:
            if kp.is_special or (tmpl := _line_kpoint_template(parent_sg, kp)) is None:
                continue
            coords, pname = tmpl
            for pval in _iter_commensurate_line_parameters(selected_primitive, coords, pname, parent_rotations, standard_basis):
                std_kv = _kvec_from_template(coords, pname, pval)
                if std_kv is None:
                    continue
                par_kv = _standard_k_to_parent(std_kv, standard_basis) if standard_basis is not None else std_kv
                if _is_special_k_equivalent(par_kv, special_k, parent_primitive, parent_rotations):
                    continue
                if any(_same_reciprocal_k_star(par_kv, ex, parent_primitive, parent_rotations) for ex in seen_stars):
                    continue
                official = [_fraction_str(pval)]
                key = (kp.label, tuple(official))
                if key in seen:
                    continue
                seen.add(key)
                seen_stars.append(par_kv)
                searches.append((kp, official, official_kparams_to_iso(parent_sg, kp.label, official, kp), std_kv))
                cnt = len(searches)
                if p_limit and cnt > p_limit:
                    raise RuntimeError(
                        f"Method 3 exact commensurate search requires at least {cnt} parametric values, "
                        f"exceeding runtime.method3_max_parametric_values={p_limit}. "
                        "Candidate generation stopped at the first proven excess; no parametric values were "
                        "truncated and no list_irreps query was started."
                    )
                if q_limit and cnt > q_limit:
                    raise RuntimeError(
                        f"Method 3 requires at least {cnt} backend queries ({cnt} list_irreps calls), "
                        f"exceeding runtime.method3_max_backend_queries={q_limit}. "
                        "Candidate generation stopped at the first proven excess; no list_irreps query was started."
                    )

        resolved: list[tuple[KPointInfo, list[str], list[str], tuple[Fraction, Fraction, Fraction], list]] = []
        for kp, off_p, iso_p, off_kv in searches:
            try:
                irreps = self._iso.list_irreps(parent_sg, kp.label, k_parameters=iso_p)
            except Exception as exc:
                raise RuntimeError(f"Method 3 failed to list irreps for {kp.label} with k parameters {off_p}") from exc
            resolved.append((kp, off_p, iso_p, off_kv, [ir for ir in irreps if self._iso._include_irrep(ir, distortion_types)]))

        p_cnt = len(searches)
        est = p_cnt + sum(len(irs) for *_, irs in resolved)
        if q_limit and est > q_limit:
            raise RuntimeError(
                f"Method 3 requires {est} backend queries ({p_cnt} list_irreps + {est - p_cnt} list_subgroups), "
                f"exceeding runtime.method3_max_backend_queries={q_limit}. Increase runtime.method3_max_backend_queries "
                "or set it to 0 for unlimited; no list_subgroups query was started and no IRs were truncated."
            )

        out: list[SubgroupInfo] = []
        for kp, off_p, iso_p, off_kv, irreps in resolved:
            for ir in irreps:
                try:
                    batch = self._iso.list_subgroups(
                        parent_sg, kp.label, ir.label, k_parameters=iso_p,
                        generate_if_missing=generate_if_missing, start_index=len(out),
                    )
                except Exception as exc:
                    raise RuntimeError(f"Method 3 failed to list subgroups for {kp.label}/{ir.label} with k parameters {off_p}") from exc
                for sg in batch:
                    sg.k_parameters = list(off_p)
                    sg.k_coordinates = [_fraction_str(v) for v in off_kv]
                    sg.k_active_raw = format_k_active(sg.opd_dir_raw or "", sg.k_coordinates or ["0", "0", "0"], parent_sg, None)
                    out.append(sg)
        return out
