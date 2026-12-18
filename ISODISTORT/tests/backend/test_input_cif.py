"""Tests for backend.input_cif; migrated without changing scientific expectations."""
from __future__ import annotations

from backend.input_cif import SymmetryValidator
from backend.input_cif import build_supercell
from backend.input_cif import coordinates_are_equal
from backend.input_cif import map_supercell_sites
from backend.input_cif import read_cif
from backend.input_cif import read_cif_space_group_number
from backend.input_cif import read_structure
from backend.input_cif import wrap_to_unit_cell
from backend.method4 import DistortionEngine
from backend.utils.lattice import centering_primitive_matrix
from backend.utils.lattice import determinant
from backend.utils.lattice import is_sublattice
from backend.utils.lattice import rational_matrix
from backend.utils.lattice import to_float_rows
from backend.utils.lattice import translation_lattice_from_cosets
from pymatgen.core import Lattice
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter
from pymatgen.io.vasp import Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from tests.support_application_session import _robustness_CIFS_DIR
import numpy as np
import pytest


# Original coverage: test_basics.py.

def test_orbit_identity_is_periodic_at_fractional_cell_boundary():
    lattice = Lattice.cubic(4.0)
    exact = Structure(lattice, ["He"], [[0.0, 0.25, 0.5]])
    wrapped_noise = Structure(lattice, ["He"], [[-1e-12, 0.25, 0.5]])
    validator = SymmetryValidator()

    exact_id = validator.validate(exact)["wyckoff_sites"][0]["orbit_id"]
    wrapped_id = validator.validate(wrapped_noise)["wyckoff_sites"][0]["orbit_id"]
    assert exact_id == wrapped_id

# Original coverage: test_pipeline_contracts.py.

def test_supercell_mapping_conserves_sites_translations_and_species():
    parent = Structure(Lattice.from_parameters(3, 4, 5, 75, 85, 65), ["Si", "O"], [[0, 0, 0], [.2, .3, .4]])
    basis = np.array([[2, 1, 0], [0, 1, 0], [0, 0, 1]])
    child = build_supercell(parent, basis)
    indices, images = map_supercell_sites(parent, child, basis)
    assert np.bincount(indices).tolist() == [2, 2]
    assert np.allclose(child.frac_coords @ basis, parent.frac_coords[indices] + images)
    assert all(site.species == parent[index].species for site, index in zip(child, indices))
    reordered = Structure.from_sites(list(reversed(child)))
    other, translations = map_supercell_sites(parent, reordered, basis)
    assert other.tolist() == indices[::-1].tolist()
    assert np.array_equal(translations, images[::-1])

@pytest.mark.parametrize("species,coords", [(["O"], [[0, 0, 0]]), (["Si"], [[.2, .2, .2]])])
def test_mapping_rejects_missing_parent_images(species, coords):
    parent = Structure(Lattice.cubic(3), ["Si"], [[0, 0, 0]])
    with pytest.raises(ValueError, match="compatible parent sites"):
        map_supercell_sites(parent, Structure(parent.lattice, species, coords), np.eye(3))

def test_mapping_rejects_two_translations_of_one_parent_site():
    parent = Structure(Lattice.cubic(1), ["Si"], [[0, 0, 0]])
    child = Structure(parent.lattice, ["Si"], [[.5, 0, 0]])
    with pytest.raises(ValueError, match="2 compatible parent sites"):
        map_supercell_sites(parent, child, np.eye(3), tolerance=.51)

# Original coverage: test_robustness.py.

def test_invalid_basis_matrix_raises():
    """非法基矢（非 3x3）必须报错。"""
    struct = Structure(Lattice.cubic(5.0), ["A"], [[0, 0, 0]])
    engine = DistortionEngine()
    with pytest.raises(ValueError):
        engine.generate_single_mode(struct, np.zeros((1, 3)),
                                    amplitude=0.1, supercell=[[1, 0], [0, 1]])

def test_corrupt_cif_raises_clear_error(tmp_path):
    """损坏的 CIF 必须给出清晰错误而非崩溃。"""
    bad = tmp_path / "bad.cif"
    bad.write_text("this is not a cif file at all\n", encoding="utf-8")
    with pytest.raises(ValueError):
        read_cif(str(bad))

def test_occupancy_is_not_silently_clamped():
    """A missing scalar mode model cannot be repaired by clipping amplitudes."""
    parent = Structure(Lattice.cubic(4), [{"Al": 0.6}], [[0, 0, 0]])
    with pytest.raises(NotImplementedError, match="occupational"):
        DistortionEngine().generate_modes(
            parent, occupancy_patterns=[(np.array([-1.0]), 5.0)],
        )
    assert parent[0].species["Al"] == 0.6

# --- from test_robustness_extended.py ---

def test_read_cif_missing_file_raises(tmp_path):
    with pytest.raises(OSError):
        read_cif(str(tmp_path / "nope.cif"))

def test_read_cif_empty_file_raises(tmp_path):
    bad = tmp_path / "empty.cif"
    bad.write_text("", encoding="utf-8")
    with pytest.raises((ValueError, KeyError, IndexError)):
        read_cif(str(bad))

def test_read_cif_garbage_raises(tmp_path):
    bad = tmp_path / "garbage.cif"
    bad.write_text("not a cif at all\n" * 10, encoding="utf-8")
    with pytest.raises((ValueError, KeyError, IndexError)):
        read_cif(str(bad))

def test_huge_supercell_atom_count():
    """超大超胞 (10,10,10)：原子数精确 = 1000×。"""
    struct = Structure(Lattice.cubic(3.0), ["Fe"], [[0, 0, 0]])
    d = DistortionEngine().generate_single_mode(
        struct, np.zeros((1, 3)), amplitude=0.0, supercell=[10, 10, 10]
    )
    assert len(d) == 1000

def test_read_cif_roundtrip_stable(tmp_path):
    """CIF 读回两次：识别空间群一致（可重复性）。"""
    cif = _robustness_CIFS_DIR / "sg123.cif"
    if not cif.exists():
        pytest.skip("测试 CIF 不存在")
    s1 = read_cif(str(cif))
    s2 = read_cif(str(cif))
    g1 = SpacegroupAnalyzer(s1, symprec=1e-3).get_space_group_number()
    g2 = SpacegroupAnalyzer(s2, symprec=1e-3).get_space_group_number()
    assert g1 == g2 == 123
    assert np.allclose(s1.frac_coords, s2.frac_coords, atol=1e-12)

# Original coverage: test_structure.py.

# --- from test_structure.py ---

def test_coordinate_utils():
    # wrap_to_unit_cell

    coords = np.array([[1.2, -0.3, 0.5]])
    wrapped = wrap_to_unit_cell(coords)
    assert abs(wrapped[0, 0] - 0.2) < 1e-6
    assert abs(wrapped[0, 1] - 0.7) < 1e-6

    # coordinates_are_equal
    assert coordinates_are_equal(np.array([0.1, 0.2, 0.3]),
                                np.array([0.1, 0.2, 0.3]))
    assert coordinates_are_equal(np.array([0.0, 0.0, 0.0]),
                                np.array([1.0, 1.0, 1.0]))
    assert coordinates_are_equal(np.array([0.2, -1.8, 3.2]),
                                np.array([2.2, 0.2, 0.2]))
    assert not coordinates_are_equal(np.array([0.0, 0.0, 0.0]),
                                    np.array([0.5, 0.0, 0.0]))
    # An unwrapped difference larger than one must never become a negative
    # "distance" and pass the tolerance check.
    assert not coordinates_are_equal(np.zeros(3), np.full(3, 2.2))

    print("✅ 坐标工具测试通过")

def test_supercell():
    # 简单立方原胞

    lattice = Lattice.cubic(5.0)
    struct = Structure(lattice, ["Na"], [[0, 0, 0]])
    supercell = build_supercell(struct, [2, 2, 2])
    assert len(supercell) == 8
    print("✅ 超胞构建测试通过")

def test_fractional_supercell_subcell():
    """回归：子群基矢行列式 < 1（带心母相的亚胞）不能走 pymatgen 整数路径。

    对应真实 bug：Fm-3m（4 原子惯用胞）的 I4/mmm 子群基矢
    det=0.5，pymatgen ``Structure * matrix`` 只接受整数矩阵，
    曾抛 LinAlgError: Singular matrix。
    """
    lattice = Lattice.cubic(3.6)
    struct = Structure(
        lattice,
        ["Fe", "Fe", "Fe", "Fe"],
        [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]],
    )
    basis = [[-0.5, 0.5, 0.0], [-0.5, -0.5, 0.0], [0.0, 0.0, 1.0]]
    sub = build_supercell(struct, basis)
    # 亚胞：4 原子 -> 2 原子（重合位点按周期合并）
    assert len(sub) == 2
    sg = SpacegroupAnalyzer(sub, symprec=1e-3).get_space_group_number()
    # 零畸变的 I4/mmm 亚胞仍为立方 Fm-3m（c/a=√2 的 bct 就是 fcc 晶格）
    assert sg == 225

    # 整数矩阵仍走原路径（回归保护）
    assert len(build_supercell(struct, np.eye(3, dtype=int))) == 4
    print("✅ 分数基矢亚胞构建测试通过")

def test_fractional_basis_expands_all_parent_translations():
    """A centered-lattice basis can be fractional and enclose several atoms."""
    parent = Structure(
        Lattice.cubic(3.0), ["Na", "Na"], [[0, 0, 0], [0.5, 0.5, 0.5]]
    )
    basis = [[1, 0, 0], [0, 1, 0], [0.5, 0.5, 1.5]]
    child = build_supercell(parent, basis)
    assert len(child) == 3
    assert child.composition == parent.composition * 1.5
    assert np.isclose(child.volume, parent.volume * 1.5)

def test_fractional_basis_rejects_nonparent_translation_even_with_integral_volume():
    """det=1 does not make a half-axis of a primitive crystal a translation."""
    parent = Structure(Lattice.cubic(3.0), ["Na"], [[0, 0, 0]])
    with pytest.raises(ValueError, match="actual parent translation lattice"):
        build_supercell(parent, np.diag([0.5, 1.0, 2.0]))

@pytest.mark.parametrize("centering", ["I", "F"])
@pytest.mark.parametrize("primitive_index", [1, 2])
@pytest.mark.parametrize("orientation", [1, -1])
def test_fractional_centered_cells_conserve_volume_atoms_and_multispecies(
    centering: str, primitive_index: int, orientation: int,
):
    translations = (
        [[0, 0, 0], [0.5, 0.5, 0.5]] if centering == "I"
        else [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]
    )
    offset = np.array([0.25, 0.125, 0.2])
    count = len(translations)
    parent = Structure(
        Lattice.cubic(4.0), ["Na"] * count + ["Cl"] * count,
        translations + [np.asarray(translation) + offset for translation in translations],
        site_properties={"species_origin": ["Na"] * count + ["Cl"] * count},
    )
    basis = np.asarray(to_float_rows(centering_primitive_matrix(centering)))
    basis[0] *= primitive_index * orientation

    child = build_supercell(parent, basis)

    assert len(child) == 2 * primitive_index
    assert child.composition["Na"] == primitive_index
    assert child.composition["Cl"] == primitive_index
    assert child.volume == pytest.approx(parent.volume * primitive_index / count)
    assert all(site.properties["species_origin"] == site.specie.symbol for site in child)

@pytest.mark.parametrize("near_integer", [2.0 - 1e-9, 1.0 - 1e-13, 1.0 + 1e-13])
@pytest.mark.parametrize("vector_input", [False, True])
def test_near_integer_cell_basis_does_not_silently_round_or_truncate(
    near_integer: float, vector_input: bool,
):
    parent = Structure(Lattice.cubic(3.0), ["Na"], [[0, 0, 0]])
    factors = [near_integer, 1, 1]
    basis = factors if vector_input else np.diag(factors)
    with pytest.raises(ValueError, match="actual parent translation lattice"):
        build_supercell(parent, basis)
    assert len(build_supercell(parent, [2.0, 1.0, 1.0])) == 2

@pytest.mark.parametrize(
    "basis", [[float("nan"), 1, 1], [float("inf"), 1, 1], [0, 1, 1], [[1, 0], [0, 1]]],
)
def test_cell_basis_requires_finite_nonsingular_three_dimensional_input(basis):
    parent = Structure(Lattice.cubic(3.0), ["Na"], [[0, 0, 0]])
    with pytest.raises(ValueError):
        build_supercell(parent, basis)

def test_shared_translation_lattice_recovers_nonconventional_input_cell():
    """Pure translations identify an uploaded doubled cell, not its HM letter."""
    cosets = [[0, 0, 0], [0.5, 0, 0]]
    lattice = translation_lattice_from_cosets(cosets)
    expected = rational_matrix([[0.5, 0, 0], [0, 1, 0], [0, 0, 1]])
    assert abs(determinant(lattice)) == abs(determinant(expected))
    assert is_sublattice(lattice, expected)
    assert is_sublattice(expected, lattice)

def test_fractional_supercell_subcell_multi_species_merge():
    """回归：多物种亚胞的周期合并不得因索引错位漏并（原子重叠）。

    对应真实 bug：NaCl（Fm-3m，4 Na + 4 Cl）的 Imm2 子群基矢 det=0.5，
    4 个 Cl 映射到亚胞后两两重合。旧合并逻辑用 ``structure[j]`` 取
    「已收集坐标」对应的物种——当 Na 先被合并跳过（coords 索引与
    structure 索引错位）后，Cl 的物种检查会拿 Cl 与 Na 比较，重合的
    Cl 无法合并，畸变结构出现原子重叠，spglib 抛
    SymmetryUndeterminedError（NaCl/MgO 外部真实结构复现）。
    """
    lattice = Lattice.cubic(5.64)
    struct = Structure(
        lattice,
        ["Na", "Na", "Na", "Na", "Cl", "Cl", "Cl", "Cl"],
        [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0],
         [0.5, 0.5, 0.5], [0, 0, 0.5], [0, 0.5, 0], [0.5, 0, 0]],
    )
    # Imm2 子群基矢（det=0.5）：8 原子 -> 4 原子（2 Na + 2 Cl）
    basis = [[0.0, 0.0, -1.0], [-0.5, 0.5, 0.0], [0.5, 0.5, 0.0]]
    sub = build_supercell(struct, basis)
    assert len(sub) == 4, f"亚胞应合并为 4 原子，实际 {len(sub)}"
    # 无原子重叠：合并后恰为 2 Na + 2 Cl（str 为 "Na1"/"Cl1" 形式）
    species_list = [str(s.species) for s in sub]
    assert species_list.count("Cl1") == 2 and species_list.count("Na1") == 2
    print("✅ 多物种亚胞合并回归测试通过")

def test_symmetry_validator():
    # NaCl 结构（P 原胞：Na 与 Cl 各一个，晶系为 Pm-3m #221）

    lattice = Lattice.cubic(5.63)
    struct = Structure(
        lattice,
        ["Na", "Cl"],
        [[0, 0, 0], [0.5, 0.5, 0.5]],
    )
    validator = SymmetryValidator()
    result = validator.validate(struct)

    assert result["space_group_number"] == 221
    assert len(result["wyckoff_sites"]) == 2
    assert not result["has_disorder"]

    print("✅ 对称性校验测试通过")
    print(f"   空间群: #{result['space_group_number']} ({result['space_group_symbol']})")
    print(f"   Wyckoff 位置: {[s['wyckoff_letter'] for s in result['wyckoff_sites']]}")

def test_symmetry_validator_tolerance_is_cartesian_and_cell_scaled():
    small = Structure(Lattice.cubic(4.0), ["Na"], [[0, 0, 0]])
    large = Structure(Lattice.cubic(10.0), ["Na"], [[0, 0, 0]])
    validator = SymmetryValidator(tolerance=1e-3, angle_tolerance_degrees=2.0)

    small_result = validator.validate(small)
    large_result = validator.validate(large)
    assert small_result["symmetry_tolerance_angstrom"] == 1e-3
    assert small_result["symmetry_angle_tolerance_degrees"] == 2.0
    assert small_result["fractional_norm_tolerance_upper_bound"] == pytest.approx(
        1e-3 / 4.0
    )
    assert large_result["fractional_norm_tolerance_upper_bound"] == pytest.approx(
        1e-3 / 10.0
    )

def test_symmetry_validator_rejects_nonphysical_tolerances():
    with pytest.raises(ValueError, match="positive Å"):
        SymmetryValidator(tolerance=0.0)
    with pytest.raises(ValueError, match="positive degree"):
        SymmetryValidator(angle_tolerance_degrees=float("nan"))

# --- from test_format_compat.py ---

def _sg(path) -> int:
    return SpacegroupAnalyzer(read_cif(str(path)), symprec=1e-3) \
        .get_space_group_number()

def test_same_structure_different_cif_writings(tmp_path):
    """同一 SrTiO₃ 结构：不同写法 CIF 识别一致（Pm-3m #221）。"""
    lattice = [[3.905, 0, 0], [0, 3.905, 0], [0, 0, 3.905]]
    base = Structure(
        lattice,
        ["Sr", "Ti", "O", "O", "O"],
        [[0, 0, 0], [0.5, 0.5, 0.5],
         [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]],
    )
    a = tmp_path / "srtio3_default.cif"
    b = tmp_path / "srtio3_symprec.cif"
    c = tmp_path / "srtio3_primitive.cif"
    CifWriter(base).write_file(str(a))
    CifWriter(base, symprec=1e-3).write_file(str(b))
    CifWriter(base.get_primitive_structure()).write_file(str(c))
    assert _sg(a) == 221
    assert _sg(b) == 221
    # 原胞写法：P 心原胞读回仍识别为 Pm-3m
    assert SpacegroupAnalyzer(
        read_cif(str(c)), symprec=1e-3).get_space_group_number() == 221

def test_cif_space_group_number_comes_from_first_structure_block(tmp_path):
    """FullProf metadata blocks must not override the loaded structure block."""
    path = tmp_path / "fullprof_multiblock.cif"
    path.write_text(
        """data_global
_space_group_IT_number 1
_publ_section_title 'metadata only'

data_structure
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 6.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_IT_number 139
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Fe1 Fe 0 0 0
""",
        encoding="utf-8",
    )

    assert len(read_cif(path)) > 0
    assert read_cif_space_group_number(path) == 139

def test_poscar_roundtrip_read_structure(tmp_path):
    """VASP POSCAR 输入：read_structure 读取并识别空间群。"""
    lattice = [[3.6, 0, 0], [0, 3.6, 0], [0, 0, 3.6]]
    base = Structure(lattice, ["Fe", "Fe"],
                     [[0, 0, 0], [0.5, 0.5, 0.5]])
    poscar_path = tmp_path / "POSCAR"
    Poscar(base).write_file(str(poscar_path))
    s = read_structure(str(poscar_path))
    assert len(s) == 2
    sg = SpacegroupAnalyzer(s, symprec=1e-3).get_space_group_number()
    assert sg == 229  # 体心立方 Im-3m

def test_unknown_format_raises(tmp_path):
    """未知格式（如 .txt）必须明确报错，不静默。"""
    bad = tmp_path / "input.txt"
    bad.write_text("some text", encoding="utf-8")
    with pytest.raises(ValueError):
        read_structure(str(bad))

def test_primitive_vs_conventional_equivalent():
    """原胞/惯用胞写法：同一晶体的格点等价性（供 Method1 lattice 去重依据）。"""
    from pymatgen.analysis.structure_matcher import StructureMatcher

    # 体心立方 Fe（2 原子惯用胞；原胞 1 原子）
    cubic = Structure([[3.6, 0, 0], [0, 3.6, 0], [0, 0, 3.6]],
                      ["Fe", "Fe"], [[0, 0, 0], [0.5, 0.5, 0.5]])
    conv = SpacegroupAnalyzer(cubic).get_conventional_standard_structure()
    prim = cubic.get_primitive_structure()
    assert SpacegroupAnalyzer(conv, symprec=1e-3).get_space_group_number() == 229
    assert SpacegroupAnalyzer(prim, symprec=1e-3).get_space_group_number() == 229
    # 两种写法的格点应等价（原胞归约后由 StructureMatcher 判定）
    m = StructureMatcher(primitive_cell=True)
    assert m.fit(conv, prim), "惯用胞与原胞应格点等价"


def _literature_cif(rows, *, occupancy=True):
    return """data_measured
_cell_length_a 400
_cell_length_b 4
_cell_length_c 5
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_IT_number 1
_space_group_name_H-M_alt 'P 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
""" + ("_atom_site_occupancy\n" if occupancy else "") + rows + "\n"


@pytest.mark.parametrize("token", ["?", ".", "-.2", "NaN", "1.2"])
@pytest.mark.parametrize("reader", [read_structure, read_cif, read_cif_space_group_number])
def test_literature_invalid_occupancy_is_not_full_or_discarded(tmp_path, reader, token):
    path = tmp_path / "invalid.cif"
    path.write_text(_literature_cif(f"Na1 Na 0 0 0 .7\nK1 K 0 0 0 {token}"))
    with pytest.raises(ValueError, match="occupancy"):
        reader(path)


def test_literature_cif_preserves_measured_coordinates_and_omitted_occupancy(tmp_path):
    path = tmp_path / "exact.cif"
    data = _literature_cif("Cl1 Cl .333363333333 .37 .43", occupancy=False)
    path.write_text("data_global\n_audit_creation_method 'source'\n" + data)
    for reader in read_structure, read_cif:
        atom = reader(path)[0]
        assert atom.species["Cl"] == 1
        assert atom.frac_coords[0] == pytest.approx(.333363333333, abs=1e-12)
    path.write_text(_literature_cif("Na1 Na .1 .2 .3 .58(2)\nK1 K .1 .2 .3 .42(2)"))
    assert read_cif(path)[0].species["Na"] == pytest.approx(.58)


@pytest.mark.parametrize("groups", [(1, 2, 1, 2), (1, 2, 2, 1)])
def test_literature_group_correlations_are_not_independent_marginals(tmp_path, groups):
    # Both decoratings have identical one-site means but different Na-O distances.
    labels = ("Na1 Na", "Na2 Na", "O1 O", "O2 O")
    xs = (.15, .65, .25, .75)
    rows = [f"{a} {x} 0 0 .5 A {g}" for a, x, g in zip(labels, xs, groups, strict=True)]
    path = tmp_path / "correlated.cif"
    path.write_text(_literature_cif("_atom_site_disorder_assembly\n_atom_site_disorder_group\n"
                                   + "\n".join(rows)).replace("_a 400", "_a 8"))
    with pytest.raises(ValueError, match="disorder"):
        read_cif(path)


def test_literature_occupancy_spelling_and_value(tmp_path):
    path = tmp_path / "mixed.cif"
    path.write_text(_literature_cif("K1 K .1 .2 .3 5.8(2)e-1").replace(
        "_atom_site_occupancy", "_Atom_Site.Occupancy"))
    assert read_structure(path)[0].species["K"] == pytest.approx(.58)


@pytest.mark.parametrize("tag", ["_space_group.IT_number", "_SPACE_GROUP_IT_NUMBER", "_symmetry.int_tables_number"])
def test_literature_cif_symmetry_alias_expands_same_block(tmp_path, tag):
    data = _literature_cif("Na1 Na .1 .2 .3 1").replace("_space_group_name_H-M_alt 'P 1'\n", "")
    path = tmp_path / "alias.cif"
    path.write_text(data.replace("_space_group_IT_number 1", tag + " 2"))
    assert read_cif_space_group_number(path) == 2
    assert len(read_cif(path)) == 2


@pytest.mark.parametrize("bad", ["2.5", "0", "231", "1\n_symmetry_Int_Tables_number 2"])
def test_literature_invalid_group_cannot_silently_select_setting(tmp_path, bad):
    data = _literature_cif("Na1 Na .1 .2 .3 1")
    path = tmp_path / "invalid-group.cif"
    path.write_text(data.replace("_space_group_IT_number 1", "_space_group_IT_number " + bad))
    with pytest.raises(ValueError, match="space.group"):
        read_cif(path)


@pytest.mark.parametrize("scale", [4, 400, 40000])
@pytest.mark.parametrize("axis", [0, 1, 2])
def test_literature_input_coincidence_does_not_erase_a_site(tmp_path, scale, axis):
    site = np.array([.1, .2, .3])
    site[axis] += 9e-5
    rows = "Na1 Na .1 .2 .3 .5\nK1 K " + " ".join(map(str, site)) + " .5"
    path = tmp_path / "close.cif"
    path.write_text(_literature_cif(rows).replace("_a 400", f"_a {scale}"))
    assert len(read_cif(path)) == 2


@pytest.mark.parametrize("value", ["1e-10", "1e-8", "2e-400"])
def test_literature_trace_species_cannot_rewrite_others(tmp_path, value):
    path = tmp_path / "trace.cif"
    path.write_text(_literature_cif(f"Na1 Na .1 .2 .3 {value}\nK1 K .7 .8 .9 .3"))
    with pytest.raises(ValueError, match="occupancy"):
        read_structure(path)


def test_literature_near_occupancies_not_silently_coalesced(tmp_path):
    path = tmp_path / "near.cif"
    path.write_text(_literature_cif("Na1 Na .1 .2 .3 .5\nNa2 Na .7 .8 .9 .500000001"))
    with pytest.raises(ValueError, match="occupancy"):
        read_structure(path)


def test_literature_cif_atom_aliases_modulo_cell_and_later_block(tmp_path):
    path = tmp_path / "two.cif"
    first = _literature_cif("Cl1 Cl 10000.123(4) -.1 1 1", occupancy=True)
    first = first.replace("_atom_site_", "_ATOM_SITE.").replace("_cell_", "_Cell.")
    path.write_text(first + _literature_cif("H1 H 0 0 0 ?").replace("data_measured", "data_unused"))
    pos = read_structure(path)[0].frac_coords
    np.testing.assert_allclose(pos % 1, [.123, .9, 0], atol=1e-14, rtol=0)
    path.write_text(first.replace("10000.123(4)", "."))
    with pytest.raises(ValueError, match="coordinate"):
        read_cif(path)
    path.write_text(first.replace("P 1", "P -1"))
    with pytest.raises(ValueError, match="space group"):
        read_cif(path)


def test_literature_cif_rounded_special_position_needs_multiplicity_check(tmp_path):
    path = tmp_path / "special.cif"
    data = _literature_cif("_atom_site_symmetry_multiplicity\nNa1 Na .333333 .666667 .213 1 1")
    data = data.replace("_a 400", "_a 4").replace("gamma 90", "gamma 120")
    data = data.replace("number 1", "number 143").replace("P 1", "P 3")
    path.write_text(data)
    with pytest.raises(ValueError, match="multiplicity"):
        read_structure(path)
    path.write_text(data.replace(".333333 .666667", ".3333333333333333 .6666666666666667"))
    assert len(read_structure(path)) == 1


def test_literature_cif_claimed_operations_and_unused_magnetic_block(tmp_path):
    path = tmp_path / "symmetry.cif"
    data = _literature_cif("Na1 Na .1 .2 .3 1").replace("number 1", "number 2").replace("P 1", "P -1")
    path.write_text(data+"data_unused\n_space_group_magn.name_BNS 'P 1'\n_cell_modulation_dimension 1\n")
    assert len(read_structure(path)) == 2
    path.write_text(data.replace("loop_", "loop_\n_space_group_symop_operation_xyz\n'x,y,z'\nloop_"))
    with pytest.raises(ValueError, match="space group"):
        read_structure(path)


@pytest.mark.parametrize("declaration", ["_space_group.name_Hall '-P 1'", "_space_group_name_H-M_alt 'P -1'"])
def test_literature_cif_symbol_without_number_is_consistent(tmp_path, declaration):
    path = tmp_path / "symbol.cif"
    path.write_text(_literature_cif("Na1 Na .1 .2 .3 1").replace(
        "_space_group_IT_number 1\n_space_group_name_H-M_alt 'P 1'", declaration))
    assert len(read_structure(path)) == 2
    assert read_cif_space_group_number(path) == 2


def test_literature_operations_must_close_and_preserve_metric(tmp_path):
    path = tmp_path / "ops.cif"
    data = _literature_cif("Na1 Na .12 .21 .3 1").replace("_a 400", "_a 4")
    data = data.replace("_space_group_IT_number 1\n_space_group_name_H-M_alt 'P 1'", "")
    ops = "loop_\n_space_group_symop_operation_xyz\n'x,y,z'\n'-y,x-y,z'\n"
    hexagonal = data.replace("gamma 90", "gamma 120")
    path.write_text(hexagonal.replace("loop_", ops + "loop_"))
    with pytest.raises(ValueError, match="closed"):
        read_cif(path)
    ops += "'-x+y,-x,z'\n"
    path.write_text(data.replace("loop_", ops + "loop_"))
    with pytest.raises(ValueError, match="metric"):
        read_cif(path)
    path.write_text(hexagonal.replace("loop_", ops + "loop_"))
    assert len(read_cif(path)) == 3


def test_literature_declared_hall_fixes_origin_but_type_does_not(tmp_path):
    path = tmp_path / "origin.cif"
    data = _literature_cif("Na1 Na .12 .21 .3 1").replace("number 1", "number 2")
    data = data.replace("_space_group_name_H-M_alt 'P 1'", "")
    ops = "loop_\n_space_group_symop_operation_xyz\n'x,y,z'\n'-x+1/2,-y,-z'\n"
    path.write_text(data.replace("loop_", ops + "loop_"))
    assert len(read_cif(path)) == 2
    path.write_text(data.replace("loop_", "_space_group_name_Hall '-P 1'\n" + ops + "loop_"))
    with pytest.raises(ValueError, match="Hall"):
        read_cif(path)


@pytest.mark.parametrize("field", ["_cell_modulation_dimension 1", "_atom_site_displace_Fourier_param_cos .123"])
def test_literature_no_implicit_modulation_average(tmp_path, field):
    path = tmp_path / "wave.cif"
    path.write_text(_literature_cif("Na1 Na .12 .21 .3 1").replace("loop_", field + "\nloop_"))
    with pytest.raises(ValueError, match="modulat"):
        read_cif(path)


@pytest.mark.parametrize("bad", [
    "x,y,z+unknown", "x,y,z,1", "x,y,z+1/0", "x,y,z+z", "x,y,z+1/2-1/2+1/3",
    "x,y,z+0.000000000000000000001z", "x,y,z+1/2-1/3+0",
])
def test_literature_explicit_operation_consumes_whole_expression(tmp_path, bad):
    path = tmp_path / "explicit.cif"
    data = _literature_cif("Na1 Na .12 .21 .3 1")
    path.write_text(data.replace("loop_", f"loop_\n_space_group_symop_operation_xyz\n'{bad}'\nloop_"))
    with pytest.raises(ValueError, match="operation|rotation|closed"):
        read_structure(path)


@pytest.mark.parametrize("alias", ["_symmetry_equiv_pos_as_xyz", "_SYMMETRY_EQUIV.POS_AS_XYZ"])
def test_literature_explicit_operation_aliases_require_equal_affine_sets(tmp_path, alias):
    path = tmp_path / "aliases.cif"
    data = _literature_cif("Na1 Na .12 .21 .3 1").replace("number 1", "number 2").replace("P 1", "P -1")
    old = f"loop_\n{alias}\n'x,y,z'\n'-x+1/2,-y,-z'\n"
    new = "loop_\n_space_group_symop_operation_xyz\n'-x+1/4+1/4,-y,-z'\n'x+2,y,z'\n"
    path.write_text(data.replace("loop_", old + new + "loop_"))
    assert len(read_cif(path)) == 2
    path.write_text(data.replace("loop_", old + new.replace("1/4+1/4", "1/3") + "loop_"))
    with pytest.raises(ValueError, match="conflicting"):
        read_cif_space_group_number(path)


@pytest.mark.parametrize("axis", range(3))
def test_literature_explicit_operation_sums_terms_before_expansion(tmp_path, axis):
    path = tmp_path / "shift.cif"
    data = _literature_cif("Na1 Na .12 .21 .3 1").replace("number 1", "number 2").replace("P 1", "P -1")
    parts = ["-x", "-y", "-z"]
    parts[axis] += "+1/6+1/3"
    operations = "loop_\n_space_group_symop_operation_xyz\n'x,y,z'\n'" + ",".join(parts) + "'\n"
    path.write_text(data.replace("loop_", operations + "loop_"))
    sites = read_structure(path).frac_coords
    expected = (np.eye(3)[axis] / 2 - [.12, .21, .3]) % 1
    assert np.min(np.linalg.norm(sites - expected, axis=1)) < 1e-13


@pytest.mark.parametrize("hall", [1, 2, 9, 81, 115, 228, 229, 292, 400, 433, 434, 445, 458, 486, 523, 530])
def test_literature_cif_affine_orbit_across_settings(tmp_path, hall):
    """Generate a compatible metric. Compare images, not merely their number."""
    from fractions import Fraction

    import spglib
    from pymatgen.core.operations import SymmOp

    source = spglib.get_symmetry_from_database(hall)
    rotations, shifts = source["rotations"], source["translations"]
    # Group averaging gives a positive invariant metric in this setting.
    metric = sum(r.T @ np.diag([13., 17., 23.]) @ r for r in rotations) / len(rotations)
    cell = Lattice(np.linalg.cholesky(metric))
    seed = np.array([.126371, .219173, .302791])
    expected = rotations @ seed + shifts
    data = ["data_orbit", f"_space_group_IT_number {spglib.get_spacegroup_type(hall).number}"]
    data.extend(f"_cell_length_{k} {v:.15g}" for k, v in zip("abc", cell.abc, strict=True))
    data.extend(f"_cell_angle_{k} {v:.15g}" for k, v in zip(("alpha", "beta", "gamma"), cell.angles, strict=True))
    data.extend(["loop_", "_space_group_symop.operation_xyz"])
    for rot, shift in zip(rotations[::-1], shifts[::-1], strict=True):
        terms = SymmOp.from_rotation_and_translation(rot, [0, 0, 0]).as_xyz_str().split(",")
        expr = []
        for axis, (term, t) in enumerate(zip(terms, shift, strict=True)):
            fraction = Fraction(float(t)).limit_denominator(24)
            assert abs(float(fraction) - t) < 1e-14
            expr.append(f"{term}+{fraction / 2}+{fraction / 2}+{axis + 1}")
        data.append("'" + ",".join(expr) + "'")
    data.extend(["loop_", "_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x",
                 "_atom_site_fract_y", "_atom_site_fract_z", "_atom_site_symmetry_multiplicity",
                 f"Si1 Si {seed[0]} {seed[1]} {seed[2]} {len(rotations)}"])
    path = tmp_path / "orbit.cif"
    path.write_text("\n".join(data) + "\n")
    positions = read_structure(path).frac_coords
    delta = positions[:, None, :] - expected[None, :, :]
    matches = np.max(np.abs(delta - np.rint(delta)), axis=2) < 1e-13
    assert np.all(matches.sum(axis=0) == 1) and np.all(matches.sum(axis=1) == 1)


def _magnetic_block(moment="Fe1 3 3 0", operations="'x,y,z,+1'", centering=""):
    # Hexagonal axes at 120 degrees. O is intentionally not a magnetic site.
    block = _literature_cif("Fe1 Fe 0 0 0\nO1 O .23 .14 .27", occupancy=False)
    block = block.replace("length_a 400", "length_a 4").replace("gamma 90", "gamma 120")
    block = block.replace("_space_group_IT_number 1\n_space_group_name_H-M_alt 'P 1'\n", "")
    return block + f"""loop_
_space_group_symop_magn_operation.xyz
{operations}
{centering}
loop_
_atom_site_moment.label
_atom_site_moment.crystalaxis_x
_atom_site_moment.crystalaxis_y
_atom_site_moment.crystalaxis_z
{moment}
"""


@pytest.mark.parametrize("stem", ["_atom_site_moment.", "_ATOM_SITE_MOMENT_", "_Atom_Site_Moment."])
@pytest.mark.parametrize("gamma", [60, 90, 120])
def test_magnetic_cif_crystal_axes_and_anti_translation(tmp_path, stem, gamma):
    path = tmp_path / "axes.cif"
    centering = "loop_\n_SPACE_GROUP_SYMOP_MAGN_CENTERING.XYZ\n'x,y,z,+1'\n'x,y,z+1/2,-1'"
    text = _magnetic_block("Fe1 3.0(2) 30(2)e-1 0", centering=centering)
    text = text.replace("_atom_site_moment.", stem).replace("gamma 120", f"gamma {gamma}")
    path.write_text(text.replace("length_a 4", "length_a 7"))
    sites = read_structure(path)
    fe = sorted([s for s in sites if s.specie.symbol == "Fe"], key=lambda s: s.frac_coords[2])
    assert len(fe) == 2 and len(sites) == 4
    np.testing.assert_allclose([s.frac_coords[2] for s in fe], [0, .5], rtol=0, atol=1e-14)
    a, b = [v / np.linalg.norm(v) for v in sites.lattice.matrix[:2]]
    vectors = [s.properties["magmom"].global_moment for s in fe]
    np.testing.assert_allclose(vectors, [3 * (a+b), -3 * (a+b)], rtol=0, atol=2e-14)
    assert np.linalg.norm(vectors[0])**2 == pytest.approx(18*(1 + np.cos(np.radians(gamma))), abs=1e-13)
    assert all(abs(s.properties["magmom"]) == 0 for s in sites if s.specie.symbol == "O")


@pytest.mark.parametrize("moments", [
    "Fe1 ? 1 2", "Fe1 0 0 .", "Fe1 2 NaN 0", "Fe1 1e500 0 0", "Fe1 0 0 1e-900",
    "Fe1 1e-10 0 0", "Fe5 0 0 1", "Fe1 0 0 1\nFe1 0 0 2", "Fe1 3 3 0\nO1 0 1 ?",
])
def test_magnetic_cif_never_discards_explicit_moment(tmp_path, moments):
    path = tmp_path / "bad.cif"
    path.write_text(_magnetic_block(moments))
    with pytest.raises(ValueError, match="magCIF"):
        read_cif(path)


@pytest.mark.parametrize("axis", "xyz")
def test_magnetic_cif_incomplete_columns(tmp_path, axis):
    path = tmp_path / "missing.cif"
    path.write_text(_magnetic_block("Fe1 2 1").replace(f"_atom_site_moment.crystalaxis_{axis}\n", ""))
    with pytest.raises(ValueError, match="magCIF"):
        read_cif_space_group_number(path)


@pytest.mark.parametrize("operation", [
    "x,y,z,-1", "-x,-y,-z,-1", "x,y,z+1/3,-1", "x,y,z,0", "x,y,z", "x,y,z,1,1",
])
def test_magnetic_cif_rejects_inconsistent_signed_actions(tmp_path, operation):
    path = tmp_path / "conflict.cif"
    path.write_text(_magnetic_block(operations=f"'x,y,z,+1'\n'{operation}'"))
    with pytest.raises(ValueError, match=r"magCIF|not closed"):
        read_cif(path)


def test_magnetic_cif_axial_inversion_and_zero_stabilizer(tmp_path):
    path = tmp_path / "fixed.cif"
    for sign, moment, norm in [(1, "Fe1 3 3 0", 3.), (-1, "Fe1 0 0 0", 0.)]:
        # The representative appears before identity. Result must not depend on loop order.
        path.write_text(_magnetic_block(moment, f"'-x,-y,-z,{sign:+d}'\n'x,y,z,+1'"))
        fe, = [s for s in read_cif(path) if s.specie.symbol == "Fe"]
        assert abs(fe.properties["magmom"]) == pytest.approx(norm, abs=1e-13)


@pytest.mark.parametrize("second,count", [("1 0 0", 1), ("0 1 0", 2), ("-1 0 0", 2)])
def test_magnetic_primitive_respects_vector_directions(tmp_path, second, count):
    path = tmp_path / "magnetic.cif"
    text = _magnetic_block(f"Fe1 1 0 0\nFe2 {second}").replace("O1 O .23 .14 .27", "Fe2 Fe 0 0 .5")
    path.write_text(text.replace("gamma 120", "gamma 90"))
    full = read_cif(path)
    reduced = read_cif(path, primitive=True)
    assert len(reduced) == count
    assert reduced.volume == pytest.approx(full.volume * count/2)
    for site in full:
        delta = reduced.frac_coords - reduced.lattice.get_fractional_coords(site.coords)
        match, = np.flatnonzero(np.all(np.abs(delta - np.rint(delta)) < 1e-13, axis=1))
        np.testing.assert_array_equal(reduced[match].properties["magmom"].global_moment,
                                      site.properties["magmom"].global_moment)


def test_magnetic_weak_transverse_component(tmp_path):
    path = tmp_path / "weak.cif"
    path.write_text(_magnetic_block("Fe1 3 1e-14 0").replace("gamma 120", "gamma 90"))
    with pytest.raises(ValueError, match="magCIF moment lost"):
        read_cif(path)


@pytest.mark.parametrize("declaration", [
    "_space_group_magn.number_BNS 1.2", "_space_group_magn.name_BNS 'P -1'",
    "_space_group_magn.number_BNS 1.1\n_space_group_magn.name_BNS 'P -1'",
    "_space_group_magn.number_BNS 1.99", "_space_group_magn.number_BNS 1",
    "_space_group_magn.number_BNS 1.1\n_space_group_magn.transform_BNS_Pp_abc 'a,a,c;0,0,0'",
    "_space_group_magn.number_BNS 1.1\n_space_group_magn.transform_BNS_Pp_abc '2a,b,c;0,0,0'",
])
def test_magnetic_bns_must_agree_with_operations(tmp_path, declaration):
    path = tmp_path / "conflicting-bns.cif"
    path.write_text(_magnetic_block() + declaration + "\n")
    with pytest.raises(ValueError, match="BNS"):
        read_cif(path)


@pytest.mark.parametrize("explicit", [True, False])
def test_magnetic_bns_setting_origin_and_axis_change(tmp_path, explicit):
    path = tmp_path / "setting.cif"
    for number, transform, extra, shift, parity in [
        ("2.4", "a,b,c;1/8,0,0", "-x+1/4,-y,-z,+1", [.25, 0, 0], 1),
        ("1.3", "b,c,a;0,0,0", "x+1/2,y,z,-1", [.5, 0, 0], -1),
    ]:
        block = _magnetic_block("Fe1 0 0 2", operations=f"'x,y,z,+1'\n'{extra}'")
        if not explicit:
            block = block[:block.index("loop_\n_space_group_symop_magn")] + block[block.index("loop_\n_atom_site_moment"):]
        block += f"_space_group_magn.number_BNS {number}\n"
        path.write_text(block + f"_space_group_magn.transform_BNS_Pp_abc '{transform}'\n")
        sites = sorted((s for s in read_cif(path) if s.specie.symbol == "Fe"), key=lambda s: s.frac_coords[0])
        assert len(sites) == 2
        np.testing.assert_allclose(sites[1].frac_coords, shift, atol=1e-14)
        np.testing.assert_allclose(sites[1].properties["magmom"].global_moment, [0, 0, 2*parity], atol=1e-14)
        if explicit:
            # The type alone does not fix the axes or origin. An explicit setting does.
            path.write_text(block)
            assert len(read_cif(path)) == 4
            path.write_text(block + "_space_group_magn.transform_BNS_Pp_abc 'a,b,c;0,0,0'\n")
            with pytest.raises(ValueError, match="BNS"):
                read_cif(path)


def test_magnetic_rounding_ambiguous_orbit_is_not_snapped(tmp_path):
    path = tmp_path / "orbit.cif"
    block = _magnetic_block("Fe1 0 0 2", "'x,y,z,+1'\n'-y,x-y,z,+1'\n'-x+y,-x,z,+1'")
    path.write_text(block.replace(".23 .14", ".33333 .66667"))
    with pytest.raises(ValueError, match="multiplicity"):
        read_cif(path)
    # Precision distinguishes the special position from a fully split orbit.
    for coordinates, count in [(".3333333333333333 .6666666666666666", 1), (".33332 .66667", 3),
                               (".33333 .66666", 3)]:
        path.write_text(block.replace(".23 .14", coordinates))
        assert len([s for s in read_cif(path) if s.specie.symbol == "O"]) == count
    declared = block.replace("_atom_site_fract_z", "_atom_site_fract_z\n_atom_site_symmetry_multiplicity")
    declared = declared.replace("Fe1 Fe 0 0 0", "Fe1 Fe 0 0 0 1")
    path.write_text(declared.replace(".23 .14 .27", ".33333 .66667 .27 3"))
    assert len(read_cif(path)) == 4


def test_magnetic_setting_translation_quotient(tmp_path):
    # An ordinary doubled cell has two identical spins; an anti-translation
    # cannot be used as a primitive translation to halve a magnetic cell.
    path = tmp_path / "quotient.cif"
    transform = "_space_group_magn.transform_BNS_Pp_abc"
    block = _magnetic_block("Fe1 0 0 2", "'x,y,z,+1'\n'x,y,z+1/2,+1'")
    block += f"_space_group_magn.number_BNS 1.1\n{transform} 'a,b,1/2c;0,0,0'\n"
    path.write_text(block)
    assert len(read_cif(path)) == 4
    path.write_text(block.replace("1/2,+1", "1/2,-1"))
    with pytest.raises(ValueError, match="BNS"):
        read_cif(path)
    path.write_text(_magnetic_block() + f"_space_group_magn.number_BNS 1.3\n{transform} 'a,b,2c;0,0,0'\n")
    with pytest.raises(ValueError, match="BNS"):
        read_cif(path)


def test_magnetic_setting_centered_standard_cell(tmp_path):
    # The C-centering of BNS 5.13 becomes an integer translation in a primitive cell.
    path = tmp_path / "centered.cif"
    block = _magnetic_block("Fe1 0 0 0", "'x,y,z,+1'\n'y,x,-z,+1'")
    block += "_space_group_magn.number_BNS 5.13\n_space_group_magn.transform_BNS_Pp_abc 'a-b,a+b,c;0,0,0'\n"
    path.write_text(block)
    assert len(read_cif(path)) == 3


@pytest.mark.parametrize("rotated_first", [True, False])
def test_magnetic_primitive_is_independent_of_stabilizer_order(tmp_path, rotated_first):
    path = tmp_path / "order.cif"
    half = ["'y,x,-z+1/2,+1'", "'x,y,z+1/2,+1'"]
    if not rotated_first:
        half.reverse()
    operations = "\n".join(["'x,y,z,+1'", *half, "'y,x,-z,+1'"])
    text = _magnetic_block("Fe1 1 1 0", operations).replace("gamma 120", "gamma 60")
    path.write_text(text.replace("O1 O .23 .14 .27\n", ""))
    reduced = read_cif(path, primitive=True)
    assert len(reduced) == 1
    np.testing.assert_allclose(reduced[0].properties["magmom"].global_moment,
                               [1.5, np.sqrt(3)/2, 0], atol=2e-14, rtol=0)
