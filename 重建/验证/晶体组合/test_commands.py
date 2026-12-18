"""Independent command-state and exact-stabilizer controls. No native outputs."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import compare_groups as g


class CommandTest(unittest.TestCase):
    def query(self, text):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "commands"
            path.write_text(text, encoding="ascii")
            return g.read_commands(path)

    def test_reset(self):
        self.assertEqual(self.query("""VALUE PARENT 2
VALUE IRREP GP1
VALUE KVALUE 3,1/3,0,0
VALUE IRREP GM1+
DISPLAY ISOTROPY
QUIT"""), (2, "GM1+", g.ZERO))

    def test_normalization_and_stop(self):
        self.assertEqual(self.query("""value\tparent 2
value irrep gp1
value kvalue 3, 1/3, 0, 0
display isotropy
quit
VALUE PARENT 1
VALUE IRREP GM1"""), (2, "GP1", (g.F(1, 3), 0, 0)))

    def test_multiple_queries_need_separate_results(self):
        with self.assertRaises(ValueError):
            self.query("VALUE PARENT 1\nVALUE IRREP GM1\nDISPLAY ISOTROPY\nDISPLAY ISOTROPY")

    def test_selector_and_dimension(self):
        for dim in ("03", "+3"):
            query = f"VALUE PARENT 2\nVALUE FIELD POLAR\nVALUE IRREP GP1\nVALUE KVALUE {dim},1/3,0,0\nDISPLAY ISOTROPY"
            self.assertEqual(self.query(query), (2, "GP1", (g.F(1,3), 0, 0)))
        with self.assertRaises(ValueError):
            self.query("VALUE PARENT 2\nVALUE IRREP GM1+\nVALUE FIELD AXIAL\nDISPLAY ISOTROPY")

    def test_stabilizer(self):
        small = g.Subgroup("identity", g.Lattice(g.I), ((g.I, g.ZERO),), fixed_dimension=1, group_index=2)
        self.assertEqual(g.validate_group(small, g.parent_operations(2), "GM1-", g.ZERO), 1)
        with self.assertRaises(ValueError):
            g.validate_group(small, g.parent_operations(2), "GM1+", g.ZERO)


if __name__ == "__main__":
    unittest.main()
