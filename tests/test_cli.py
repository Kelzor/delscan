"""End-to-end tests of the command line, on a tiny synthetic tree and genotype set.

Needs the package installed (or `pip install -e .`) with numpy available.
Run:  python -m unittest discover -s tests
"""
import csv
import os
import subprocess
import sys
import tempfile
import unittest

from delscan.cli import sample_name

TREE = "((A:1,B:1)90/90:1,(C:1,D:1)90/90:1,(E:1,F:1)90/90:1,OUT:2);"
SAMPLES = ["A", "B", "C", "D", "E", "F", "OUT"]
COLS = ["sample", "region_id", "contig", "start", "end", "length", "genotype", "obs_reads",
        "exp_reads", "ratio", "log10p_present", "breadth", "flank_breadth", "lambda_src",
        "masked_frac", "sample_mean_depth"]
# region -> tips that lost it (R1: one clade of two; R2: two unrelated tips; R3: one tip)
LOST = {"R1": {"A", "B"}, "R2": {"A", "C"}, "R3": {"E"}}
START = {"R1": 1000, "R2": 2000, "R3": 3000}


def write_text(path, text):
    with open(path, "w") as fh:
        fh.write(text)


def read_text(path):
    with open(path) as fh:
        return fh.read()


def run(*args):
    return subprocess.run([sys.executable, "-m", "delscan", *args], capture_output=True, text=True)


def write_genotypes(directory):
    for i, sample in enumerate(SAMPLES, 1):
        with open(os.path.join(directory, "%d.tsv" % i), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(COLS)
            for rid, lost in LOST.items():
                s = START[rid]
                if sample in lost:
                    row = [sample, rid, "chr", s, s + 300, 300, "DEL", 0, 100, 0, -40, 0, 1, "flank", 0, 20]
                else:
                    row = [sample, rid, "chr", s, s + 300, 300, "PRESENT", 100, 100, 1.0, -0.3, 1, 1, "flank", 0, 20]
                w.writerow(row)


class TestSampleName(unittest.TestCase):
    def test_strips_pipeline_suffixes_in_any_order(self):
        self.assertEqual(sample_name("x/S1_udgnone.trimmed.QNAMEfiltered.bam"), "S1")
        self.assertEqual(sample_name("x/S1_rmdup.QNAMEfiltered.bam"), "S1")
        self.assertEqual(sample_name("S1.bam"), "S1")

    def test_regex_group_wins_when_it_matches(self):
        self.assertEqual(sample_name("x/Site_ID42_extra.bam", r"(ID\d+)"), "ID42")
        self.assertEqual(sample_name("x/NoMatchHere.bam", r"(ID\d+)"), "NoMatchHere")


class TestCommandLine(unittest.TestCase):
    def test_version_and_help(self):
        r = run("--version")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertTrue(r.stdout.strip() or r.stderr.strip())
        for sub in ("scan", "merge", "genotype", "collate", "events", "tree", "check"):
            self.assertEqual(run(sub, "--help").returncode, 0, sub)
        self.assertIn("--sample-regex", run("genotype", "--help").stdout)
        self.assertIn("--k-method", run("genotype", "--help").stdout)

    def test_events_tree_check_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            geno = os.path.join(tmp, "geno")
            os.mkdir(geno)
            write_genotypes(geno)
            tree = os.path.join(tmp, "t.nwk")
            write_text(tree, TREE)
            events = os.path.join(tmp, "events.tsv")
            page = os.path.join(tmp, "page.html")

            r = run("events", tree, "OUT", geno, events)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            by = {}
            with open(events, newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    by.setdefault(row["region_id"], []).append(row)
            self.assertEqual({k: len(v) for k, v in by.items()}, {"R1": 1, "R2": 2, "R3": 1})
            carriers = {k: set(c for row in v for c in row["carriers"].split(";") if c) for k, v in by.items()}
            self.assertEqual(carriers, LOST)

            r = run("tree", tree, "OUT", events, page, "--title", "synthetic")
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn('id="data"', read_text(page))

            expect = os.path.join(tmp, "expect.tsv")
            write_text(expect, "R1\t1000\t2\n")
            r = run("check", page, expect)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("all assertions passed", r.stdout)


if __name__ == "__main__":
    unittest.main()
