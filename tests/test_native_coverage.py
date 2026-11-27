import unittest

from tools.audit_native_coverage import attach_evidence, function_inventory, unpack_evidence


class NativeCoverageTests(unittest.TestCase):
    def inventory(self):
        return function_inventory(
            "00004000 T alpha\n00004000 W alias\n00004010 t beta\n00005000 D data\n",
            "00004000 g     F .text\t00000010 alpha\n"
            "00004000  w    F .text\t00000010 alias\n"
            "00004010 l     F .text\t00000010 beta\n"
            "00005000 g     O .data\t00000004 data\n",
            "00004000 <alpha>:\n00004010 <beta>:\n")

    def evidence(self, normal, operation="procedure_pseudo_code", procedure="alpha"):
        return {"evidence_id": "ev_test", "operation": operation,
                "subject": {"digest": {"sha256": "abc"}},
                "parameters": {"procedure": procedure}, "normalized_result": normal}

    def test_aliases_count_once_and_data_excluded(self):
        rows, counts = self.inventory()
        self.assertEqual(counts["nm_code_symbol_records"], 3)
        self.assertEqual(counts["elf_function_symbol_records"], 3)
        self.assertEqual(counts["inventory_unique_addresses"], 2)
        self.assertEqual(rows[0]["names"], ["alpha", "alias"])

    def test_weak_data_symbol_is_kept_separate_from_functions(self):
        rows, counts = function_inventory(
            "00004000 T alpha\n00005000 W data_start\n",
            "00004000 g     F .text\t00000010 alpha\n"
            "00005000  w      .data\t00000000 data_start\n",
            "00004000 <alpha>:\n")
        self.assertEqual(counts["inventory_unique_addresses"], 2)
        self.assertEqual(counts["elf_function_unique_addresses"], 1)
        self.assertEqual(rows[1]["entry_kind"], "unconfirmed_code_candidate_or_label")

    def test_success_duplicate_and_wrong_artifact(self):
        rows, _ = self.inventory()
        ev = self.evidence("void alias() { return; }", procedure="alias")
        for _ in range(2):
            accepted, errors = attach_evidence(rows, "abc", ev, {"path": "raw.json"})
            self.assertEqual(len(accepted), 1)
            self.assertEqual(errors, [])
        self.assertEqual(len(rows[0]["rea_pseudocode"]), 1)
        self.assertEqual(attach_evidence(rows, "other", ev, {})[1][0]["reason"],
                         "subject_sha256_mismatch_or_missing")

    def test_empty_pseudocode_cannot_count_as_coverage(self):
        for code in (None, "", " \n"):
            rows, _ = self.inventory()
            accepted, errors = attach_evidence(rows, "abc", self.evidence(code), {})
            self.assertFalse(accepted)
            self.assertEqual(errors[0]["reason"], "empty_or_missing_pseudocode")

    def test_tool_error_overrides_apparent_success_payload(self):
        ev = self.evidence("void alpha() {}")
        records, error = unpack_evidence({"response": {"result": {
            "isError": True, "structuredContent": ev}}})
        self.assertEqual(records, [])
        self.assertEqual(error, "tool_error")

    def test_partial_batch_uses_canonical_identity_not_selected_alias(self):
        rows, _ = self.inventory()
        items = [
            {"address": "alias", "procedure": {"status": "resolved", "address": "0x4000"},
             "status": "ok", "pseudocode": "void alpha() {}"},
            {"address": "beta", "status": "error", "error": {"code": "provider_timeout"}},
            {"address": "beta", "status": "ok", "pseudocode": "", "procedure": {}},
            {"address": "beta", "status": "ok", "pseudocode": "void beta() {}",
             "procedure": {"status": "unknown"}},
        ]
        accepted, errors = attach_evidence(rows, "abc", self.evidence(
            {"items": items}, "batch_decompile"), {})
        self.assertEqual(len(accepted), 1)
        self.assertEqual([e["reason"] for e in errors],
                         ["item_error", "empty_or_missing_pseudocode", "procedure_identity_unknown"])
        self.assertEqual(rows[1]["rea_pseudocode"], [])

    def test_analyze_function_and_outside_inventory(self):
        rows, _ = self.inventory()
        normal = {"procedure": {"address": "0x4010"}, "pseudocode": "void beta() {}"}
        accepted, _ = attach_evidence(rows, "abc", self.evidence(normal, "analyze_function"), {})
        self.assertEqual(accepted[0]["address"], "0x4010")
        normal["procedure"]["address"] = "0x9000"
        accepted, errors = attach_evidence(rows, "abc", self.evidence(normal, "analyze_function"), {})
        self.assertFalse(accepted)
        self.assertEqual(errors[0]["reason"], "entry_outside_inventory")

    def test_ambiguous_symbol_is_not_inferred(self):
        rows, _ = self.inventory()
        rows[1]["names"].append("alpha")
        accepted, errors = attach_evidence(rows, "abc", self.evidence("void alpha() {}"), {})
        self.assertFalse(accepted)
        self.assertEqual(errors[0]["reason"], "unmatched_or_ambiguous_symbol")

    def test_manifests_and_schemas_are_not_evidence(self):
        self.assertEqual(unpack_evidence({"evidence_id": "ev_fake", "extracted_path": "file.c"}), ([], None))
        self.assertEqual(unpack_evidence({"response": {"result": {"tools": []}}}), ([], None))


if __name__ == "__main__":
    unittest.main()
