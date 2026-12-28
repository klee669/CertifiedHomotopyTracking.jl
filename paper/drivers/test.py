"""Data-only tests: no network, tracking, or package imports."""
import csv
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest
from zipfile import ZipFile

from contextlib import redirect_stdout

from run import experiment_plan, patched_copy, check_source, ROOT, PAPER
from compare import compare, compare_file, NAMES, BATCH


class DriverTests(unittest.TestCase):
    def test_preprint_tables(self):
        # The preprint tables were checked against the PDF before freezing.
        # New verification timings belong only to 5.7-verification.csv.
        checks = (PAPER/"drivers/preprint-tables.sha256").read_text().splitlines()
        self.assertEqual(len(checks), 7)
        for line in checks:
            expected, name = line.split(maxsplit=1)
            with self.subTest(table=name):
                self.assertEqual(hashlib.sha256((ROOT/name).read_bytes()).hexdigest(), expected)

    def test_standalone_replay_summary(self):
        # The local run summarizer must recover the measured Linux totals
        # when fed the same TSVs in the local directory structure.
        spec = importlib.util.spec_from_file_location("summarize", PAPER/"verification/summarize.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        with tempfile.TemporaryDirectory() as tmp:
            for name in experiment_plan("replay"):
                source = PAPER/NAMES["replay"].format(name)
                path = Path(tmp)/name/"replay"
                path.mkdir(parents=True)
                with ZipFile(source) as z:
                    for member in z.namelist():
                        if member.endswith(".tsv"):
                            (path/Path(member).name).write_bytes(z.read(member))
            output = io.StringIO()
            with redirect_stdout(output):
                module.summarize(Path(tmp))
            with (PAPER/"tables/5.7-verification.csv").open() as stream:
                expected = list(csv.DictReader(stream))
            summary = list(csv.DictReader(io.StringIO(output.getvalue())))
            self.assertEqual(len(summary),2)
            for r,ref in zip(summary,expected,strict=True):
                for field in ("mode","stored","MiB","load_s","verification_s"):
                    self.assertEqual(r[field],ref[field])

    def test_records(self):
        # Feed original logs through the same interface used after fresh runs.
        for study, pattern in NAMES.items():
            for name, specs in experiment_plan(study).items():
                label = BATCH[study][int(name)-1] if study in BATCH else name
                source = PAPER/pattern.format(label)
                with tempfile.TemporaryDirectory() as tmp, ZipFile(source) as archive:
                    path = Path(tmp)
                    out = path/("replay" if study=="replay" else "out")
                    out.mkdir()
                    for member in archive.namelist():
                        if member.endswith((".tsv",".check")):
                            (out/Path(member).name).write_bytes(archive.read(member))
                    compare(study,name,specs,path)

    def test_mismatch(self):
        ref = b"pairs\tpassed\tminimum\tpath\n10\t5\t3\t0,1,3,4\n"
        for wrong in (ref.replace(b"\t3\t",b"\t4\t"), ref.splitlines()[0], ref+ref.splitlines()[1]):
            with self.assertRaises(AssertionError):
                compare_file("dag","sample",ref,wrong)

    def test_fixed_baseline(self):
        # No other module may be modified for the four-policy ablation.
        check_source()
        def src(root):
            return {p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                    for p in (root/"src").rglob("*.jl")}
        original = src(ROOT)
        with tempfile.TemporaryDirectory() as tmp:
            copy = patched_copy(Path(tmp)/"project")
            modified = src(copy)
            self.assertEqual(original.keys(),modified.keys())
            self.assertEqual({k for k in original if original[k]!=modified[k]}, {
                "src/certificates/format.jl","src/certificates/verify.jl",
                "src/posteriori/tubes/candidate.jl","src/posteriori/tubes/plan.jl"})
            self.assertEqual(src(ROOT),original)

    def test_frozen(self):
        traces = PAPER/"preconditioning/frozen"
        cases = set()
        for f in (PAPER/"coarsening").glob("coarsening-*.zip"):
            with ZipFile(f) as z:
                for name in z.namelist():
                    if name.endswith((".trace","-adaptive.wit")):
                        self.assertEqual(z.read(name), (traces/name).read_bytes())
                        cases.add(name)
        self.assertEqual(len(cases),24)

    def test_coverage(self):
        expected = json.loads((PAPER/"benchmark/starts.json").read_text())
        for tag, n in expected.items():
            self.assertEqual(len((PAPER/"inputs"/tag/"roots.txt").read_text().splitlines()),n)
        self.assertEqual(experiment_plan("main"),experiment_plan("replay"))
        self.assertEqual(len(expected),44)
        self.assertEqual(sum(expected.values()),3332)


if __name__=="__main__":
    unittest.main()
