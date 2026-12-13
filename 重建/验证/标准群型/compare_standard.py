"""Certify International types and affine maps between the two reported settings."""

from argparse import ArgumentParser
from dataclasses import replace
from fractions import Fraction as F
import json
from pathlib import Path
import sys

# The archived phase lives below the shared v1/v2 parsing and execution tools.
if not Path(__file__).with_name("compare_groups.py").is_file():
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from compare_groups import (I, INV, ZERO, Lattice, StandardSetting, Subgroup, add, conjugacy,
                            determinant, integer_vector, inverse, mod_one, multiply,
                            parent_operations, read_candidate, read_commands, read_native,
                            signature, subtract, transform, validate_group)
from run_cases import ISO_SHA, require, sha, verify_manifest, write_json


def affine_map(basis, origin, operators):
    back = inverse(basis)
    mapped = []
    for rotation, shift in operators:
        r = multiply(multiply(basis, rotation), back)
        t = add(transform(basis, shift), subtract(origin, transform(r, origin)))
        mapped.append((r, t))
    return tuple(mapped)


def equal_lattices(a, b):
    return (a.index == b.index and all(b.contains(v) for v in a.generators)
            and all(a.contains(v) for v in b.generators))


def same_embedding(a, b):
    return (equal_lattices(a.lattice, b.lattice)
            and signature(a.operators, b.lattice) == signature(b.operators, b.lattice))


def load_model(record, denominator):
    operations = tuple((tuple(map(tuple, op["rotation"])),
                        tuple(F(t, denominator) for t in op["translation_numerator"]))
                       for op in record["operations"])
    centring = tuple(sorted({mod_one(t) for r, t in operations if r == I}))
    require(len(centring) == record["centring_multiplicity"] and ZERO in centring,
            f"Hall {record['hall']} has inconsistent centring")
    return operations, centring


def check_certificate(group, standard, model):
    operations, centring = model
    require(determinant(standard.basis) > 0, f"{group.label}: invalid handedness of standard basis")
    embedded = Lattice(standard.basis, centring)
    require(equal_lattices(embedded, group.lattice), f"{group.label}: standard basis maps a different translation lattice")
    mapped = affine_map(standard.basis, standard.origin, operations)
    expected = signature(group.operators, group.lattice)
    require(signature(mapped, group.lattice) == expected and len(expected) * len(centring) == len(operations),
            f"{group.label}: standard origin/operations map different affine cosets")


def vector(values):
    return [str(x) for x in values]


def matrix(values):
    return [vector(row) for row in values]


def compare_settings(group, native, model, alignment, embedded_equal):
    standard = group.standard
    require(standard.number == native.international_number,
            f"{group.label}: candidate IT {standard.number} differs from native IT {native.international_number}")

    native_inverse = inverse(native.lattice.basis)
    native_origin = native.original_origin
    native_ops = affine_map(native_inverse, transform(native_inverse, subtract(ZERO, native_origin)), native.operators)
    native_frame = Lattice(I, native.lattice.centring)
    expected = signature(native_ops, native_frame)
    operations, centring = model
    native_certificate_issue = None
    try:
        native_setting = replace(standard, basis=native.lattice.basis, origin=native_origin)
        check_certificate(native, native_setting, model)
        require(all(integer_vector(row) for r, _ in native_ops for row in r),
                f"{native.label}: printed conventional basis gives a noninteger rotation")
    except ValueError as error:
        native_certificate_issue = str(error)
    s, p = alignment["parent_rotation"], alignment["parent_translation"]
    coordinate_map = multiply(multiply(native_inverse, s), standard.basis)
    offset = transform(native_inverse, subtract(add(transform(s, standard.origin), p), native_origin))

    require(equal_lattices(Lattice(coordinate_map, centring), native_frame),
            f"{group.label}: change of setting fails to carry the complete translation lattice")
    require(signature(affine_map(coordinate_map, offset, operations), native_frame) == expected,
            f"{group.label}: change of setting fails to carry the full set of affine cosets")
    return {
        "candidate": group.label,
        "native": native.label,
        "international_number": standard.number,
        "hall_number": standard.hall_number,
        "hall_symbol": standard.hall_symbol,
        "hall_choice": standard.choice,
        "fixed_dimension": group.fixed_dimension,
        "primitive_index": int(group.lattice.index),
        "affine_cosets": len(group.operators),
        "hall_centring": len(centring),
        "candidate_basis": matrix(standard.basis),
        "candidate_origin": vector(standard.origin),
        "native_basis": matrix(native.lattice.basis),
        "native_origin": vector(native_origin),
        "basis_differs": standard.basis != native.lattice.basis,
        "origin_differs": standard.origin != native_origin,
        "parent_relation": "identical" if embedded_equal else "conjugate",
        "parent_alignment": {"rotation": matrix(s), "translation": vector(p)},
        "candidate_to_native": {"matrix": matrix(coordinate_map), "offset": vector(offset)},
        "native_standard_verified": native_certificate_issue is None,
        "native_certificate_issue": native_certificate_issue,
    }


def standard_controls(catalogue, denominator):
    def certificate_for(number, basis, origin):
        record = catalogue[number]
        return (StandardSetting(number, record["hall"], record["symbol"], record["hall_symbol"],
                                record["choice"], basis, origin), load_model(record, denominator))

    basis = ((4,0,0), (0,1,0), (0,0,1))
    lattice = Lattice(basis)
    odd = Subgroup("odd inversion", lattice, ((I, ZERO), (INV, (1,0,0))))
    even = Subgroup("even inversion", lattice, ((I, ZERO), (INV, ZERO)))
    odd_setting, inversion = certificate_for(2, basis, (F(1, 2), 0, 0))
    check_certificate(odd, odd_setting, inversion)
    different_basis = ((4,4,0), (0,1,0), (0,0,1))
    check_certificate(odd, replace(odd_setting, basis=different_basis, origin=(F(5, 2),0,0)), inversion)
    require(conjugacy(odd, even, parent_operations(2)) is None, "same type incorrectly collapsed the parity classes")

    mirror = ((1,0,0), (0,-1,0), (0,0,1))
    primitive_mirror = Subgroup("primitive mirror", Lattice(I), ((I,ZERO), (mirror,ZERO)))
    mirror_setting, mirror_model = certificate_for(6, I, ZERO)
    check_certificate(primitive_mirror, mirror_setting, mirror_model)
    centred_setting, centred_mirror = certificate_for(8, I, ZERO)
    report = {"nonunique_basis_and_origin_remap": "pass", "same_type_distinct_parent_classes": "pass"}
    for name, group, setting, model in (
        ("same_IT_wrong_inversion_coset", even, odd_setting, inversion),
        ("opposite_origin", odd, replace(odd_setting, origin=(F(-1, 2),0,0)), inversion),
        ("centricity_mismatch", primitive_mirror, centred_setting, centred_mirror),
        ("left_handed_basis", odd, replace(odd_setting, basis=((-4,0,0),(0,1,0),(0,0,1))), inversion),
    ):
        try:
            check_certificate(group, setting, model)
        except ValueError as error:
            report[name] = str(error)
        else:
            raise ValueError(f"negative control accepted: {name}")
    standard_odd = replace(odd, standard=odd_setting)
    native = replace(odd, lattice=Lattice(different_basis), original_origin=(F(5, 2),0,0),
                     international_number=2)
    alignment = {"parent_rotation": I, "parent_translation": ZERO}
    require(compare_settings(standard_odd, native, inversion, alignment, True)["native_standard_verified"],
            "valid alternative native setting was not certified")
    for name, invalid_native in (
        ("native_origin_off_inversion_centre", replace(native, original_origin=(F(1, 7),0,0))),
        ("native_left_handed_basis", replace(native, lattice=Lattice(((-4,0,0),(0,1,0),(0,0,1))))),
    ):
        row = compare_settings(standard_odd, invalid_native, inversion, alignment, True)
        require(row["parent_relation"] == "identical" and not row["native_standard_verified"],
                f"{name}: changed native setting incorrectly certified or obscured the group match")
        report[name] = row["native_certificate_issue"]
    return report


def compare_case(args, name, case, input_sha, observed, catalogue, denominator):
    result = {"input": case["input"], "input_sha256": input_sha, "status": "reference_missing",
              "classes": []}
    if observed is None:
        return result
    require(observed["input"] == case["input"] and observed["input_sha256"] == input_sha,
            f"{name}: candidate and reference have different inputs")
    if observed["exit"] != 0:
        return result | {"status": "reference_error", "reference_exit": observed["exit"]}

    parent, irrep, wave = read_commands(args.verification / case["input"])
    allowed = parent_operations(parent)
    candidate_stdout = args.run / f"candidate/{name}.stdout"
    require(sha(candidate_stdout) == case["checked_stdout_sha256"] == case["optimized_stdout_sha256"],
            f"{name}: local outputs do not match the two frozen builds")
    candidate = read_candidate(candidate_stdout.read_text(), parent, irrep)
    try:
        reference = read_native((args.run / f"reference/{name}.stdout").read_text())
        native_dims = [validate_group(group, allowed, irrep, wave) for group in reference]
    except (ValueError, ZeroDivisionError) as error:
        return result | {"status": "reference_invalid", "detail": str(error)}
    if not reference:
        return result | {"status": "reference_empty"}
    result.update(candidate_classes=len(candidate), native_classes=len(reference))
    try:
        require(len(candidate) == len(reference), "subgroup class counts differ")
        matched = set()
        for group in candidate:
            dimension = validate_group(group, allowed, irrep, wave)
            standard = group.standard
            require(standard is not None, f"{group.label}: missing v2 standard setting")
            record = catalogue[standard.number]
            require((standard.hall_number, standard.symbol, standard.hall_symbol, standard.choice) ==
                    (record["hall"], record["symbol"], record["hall_symbol"], record["choice"]),
                    f"{group.label}: standard metadata disagrees with the Hall catalogue")
            model = load_model(record, denominator)
            check_certificate(group, standard, model)

            matches = []
            for i, native in enumerate(reference):
                if dimension != native_dims[i]:
                    continue
                equal = same_embedding(group, native)
                alignment = ({"parent_rotation": I, "parent_translation": ZERO} if equal
                             else conjugacy(group, native, allowed))
                if alignment is not None:
                    matches.append((i, alignment, equal))
            require(len(matches) == 1 and matches[0][0] not in matched,
                    f"{group.label}: no unique full affine match to the reference")
            index, alignment, equal = matches[0]
            result["classes"].append(compare_settings(group, reference[index], model, alignment, equal))
            matched.add(index)
        require(len(matched) == len(reference), "some native classes have no candidate")
    except (ValueError, ZeroDivisionError) as error:
        return result | {"status": "different", "detail": str(error)}
    verified = all(row["native_standard_verified"] for row in result["classes"])
    return result | {"status": "match" if verified else "reference_setting_unverified"}


def main():
    parser = ArgumentParser(description=__doc__)
    for path in ("verification", "source", "run", "out"):
        parser.add_argument(path, type=Path)
    args = parser.parse_args()
    seal = args.run / "candidate-freeze.json"
    native_seal = args.run / "reference-freeze.json"
    candidate = json.loads(seal.read_text())
    native = json.loads(native_seal.read_text())
    require(sha(seal) == native["candidate_freeze_sha256"] and native["source_unchanged"]
            and native["reference_iso_sha256"] == ISO_SHA, "reference is not bound to the frozen candidate and ELF")
    verify_manifest(args.verification, candidate["inputs"] | candidate["compiler_records"])
    verify_manifest(args.source, candidate["source"])
    verify_manifest(args.run, candidate["files"])
    verify_manifest(args.run, native["files"])

    json_path = args.verification / "hall-catalogue.json"
    catalogue_sha = sha(json_path)
    require(catalogue_sha == candidate["hall_catalogue_sha256"], "Hall catalogue differs from the frozen export")
    raw = json.loads(json_path.read_text())
    catalogue = {record["number"]: record for record in raw["space_groups"]}
    require(sorted(catalogue) == list(range(1, 231)) and len(raw["space_groups"]) == len(catalogue),
            "catalogue does not contain exactly one definition per International number")
    require(raw["fortran_sha256"] == candidate["source"]["src/hall_catalog_data.f90"],
            "Hall JSON export was not produced with the compiled Fortran table")
    denominator = raw["shift_denominator"]
    report = {"frozen_candidate_sha256": sha(seal), "frozen_reference_sha256": sha(native_seal),
              "reference_ELF_sha256": ISO_SHA, "hall_catalogue_sha256": catalogue_sha,
              "negative_controls": standard_controls(catalogue, denominator), "cases": {}}
    for name, case in candidate["cases"].items():
        if not case["positive"]:
            continue
        result = compare_case(args, name, case, candidate["inputs"][case["input"]],
                              native["cases"].get(name), catalogue, denominator)
        report["cases"][name] = result
        print(f"{name}: {result['status']} ({len(result['classes'])} setting maps)")
    report["matched_cases"] = sum(case["status"] == "match" for case in report["cases"].values())
    classes = [row for case in report["cases"].values() if case["status"] == "match" for row in case["classes"]]
    report["matched_classes"] = len(classes)
    report["international_numbers"] = sorted({row["international_number"] for row in classes})
    report["origins_differ"] = sum(row["origin_differs"] for row in classes)
    report["bases_differ"] = sum(row["basis_differs"] for row in classes)
    report["settings_differ"] = sum(row["origin_differs"] or row["basis_differs"] for row in classes)
    report["identical_embeddings"] = sum(row["parent_relation"] == "identical" for row in classes)
    report["native_settings_certified"] = sum(row["native_standard_verified"] for row in classes)
    report["different"] = [name for name, case in report["cases"].items() if case["status"] == "different"]
    report["inconclusive"] = [name for name, case in report["cases"].items() if case["status"].startswith("reference_")]
    write_json(args.out, report)
    if report["different"]:
        raise SystemExit(1)
    if report["inconclusive"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
