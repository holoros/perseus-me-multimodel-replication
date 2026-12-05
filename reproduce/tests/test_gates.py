#!/usr/bin/env python3
"""Negative tests for reproduce/lib/gates.py, run on temporary files only (no repository data is read or changed).
usage: python3 reproduce/tests/test_gates.py"""
import contextlib, hashlib, importlib.util, io, os, tempfile, unittest
from pathlib import Path
SPEC = importlib.util.spec_from_file_location("gates", Path(__file__).resolve().parents[1] / "lib" / "gates.py")
gates = importlib.util.module_from_spec(SPEC); SPEC.loader.exec_module(gates)
def quiet(f, *a):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf): rc = f(*a)
    return rc, buf.getvalue()
class ContractRows(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.TemporaryDirectory(); d = Path(self.d.name); os.environ["TEST_GATES_ROOT"] = str(d)
        (d / "t.csv").write_text("A,B\n1,2\n3,4\n5,6\n")                      # header plus 3 data rows
        self.md5 = hashlib.md5((d / "t.csv").read_bytes()).hexdigest()
    def tearDown(self): self.d.cleanup(); os.environ.pop("TEST_GATES_ROOT", None)
    def contract(self, rows):
        c = Path(self.d.name) / "c.yaml"
        c.write_text(f"roots: {{r: TEST_GATES_ROOT}}\ninputs:\n  - {{id: t, root: r, path: t.csv, access: public, columns: [A, B], rows: {rows}, md5: {self.md5}}}\n")
        return quiet(gates.contract, str(c))
    def test_right_row_count_passes(self):
        rc, out = self.contract(3); self.assertEqual(rc, 0, out)
    def test_wrong_row_count_fails(self):
        rc, out = self.contract(4); self.assertEqual(rc, 1, out); self.assertIn("FAIL", out); self.assertIn("differ from pinned 4", out)
class FrozenRepo(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.TemporaryDirectory(); d = Path(self.d.name); (d / "frozen/T/sub").mkdir(parents=True)
        self.body = b"print(1)\n"; (d / "frozen/T/sub/a.py").write_bytes(self.body); m = hashlib.md5(self.body).hexdigest()
        (d / "lin.tsv").write_text(f"tree\tpath\toriginal_md5\tstaged_md5\tstatus\tsubstitutions\nT\tsub/a.py\t{m}\t{m}\tunchanged\t\n")
        (d / "stack.tsv").write_text(f"tree\tpath\tmd5\tx\nT\tsub/a.py\t{m}\t0\n")
    def tearDown(self): self.d.cleanup()
    def run_gate(self): d = Path(self.d.name); return quiet(gates.frozen_repo, str(d / "lin.tsv"), str(d / "frozen"), str(d / "stack.tsv"))
    def test_clean_tree_passes(self):
        rc, out = self.run_gate(); self.assertEqual(rc, 0, out); self.assertIn("1 of 1 files match", out)
    def test_one_byte_change_fails(self):
        (Path(self.d.name) / "frozen/T/sub/a.py").write_bytes(b"print(2)\n"); rc, out = self.run_gate(); self.assertEqual(rc, 1, out)
    def test_unlisted_file_fails(self):
        (Path(self.d.name) / "frozen/T/sub/extra.py").write_text("x=1\n"); rc, out = self.run_gate(); self.assertEqual(rc, 1, out); self.assertIn("UNLISTED file under frozen/: T/sub/extra.py", out)
    def test_unlisted_file_at_top_level_fails(self):
        (Path(self.d.name) / "frozen/stray.txt").write_text("x\n"); rc, out = self.run_gate(); self.assertEqual(rc, 1, out)
    def test_symlink_replacing_listed_file_fails(self):
        d = Path(self.d.name); (d / "outside.py").write_bytes(self.body); f = d / "frozen/T/sub/a.py"; f.unlink(); f.symlink_to(d / "outside.py")
        rc, out = self.run_gate(); self.assertEqual(rc, 1, out); self.assertIn("SYMLINK under frozen/", out)
    def test_extra_symlink_fails(self):
        d = Path(self.d.name); (d / "frozen/T/link.py").symlink_to(d / "frozen/T/sub/a.py"); rc, out = self.run_gate(); self.assertEqual(rc, 1, out)
    def test_missing_file_fails(self):
        (Path(self.d.name) / "frozen/T/sub/a.py").unlink(); rc, out = self.run_gate(); self.assertEqual(rc, 1, out)
if __name__ == "__main__": unittest.main(verbosity=2)
