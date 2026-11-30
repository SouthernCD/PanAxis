import csv
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path

from panaxis import GeneLocus, build_coordinates


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "genes.tsv"


def cli(*args, cwd):
    return subprocess.run(
        [sys.executable, "-m", "panaxis", *map(str, args)],
        cwd=cwd, capture_output=True, text=True,
    )


class PanAxisTests(unittest.TestCase):
    def test_build_and_locate_from_outside_tool_directory(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            genes = root / "genes.tsv.gz"
            with gzip.open(genes, "wb") as target:
                target.write(EXAMPLE.read_bytes())
            inventory = root / "inventory.txt"
            inventory.write_text("\n".join(f"HOG_{name}" for name in "ABCDEXZQ") + "\n")
            output = root / "results"
            command = ("build", "--genes", genes, "--output-dir", output, "--hog-inventory", inventory,
                       "--chromosome-order", "Chr02", "Chr01")
            result = cli(*command, cwd=root)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("8 HOGs, 6 placed", result.stdout)
            with (output / "coordinates.tsv").open() as handle:
                order = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(order[0]["chromosome"], "Chr02")
            by_hog = {row["hog"]: row for row in order}
            self.assertEqual(by_hog["HOG_X"]["rank"], "2")
            self.assertEqual((by_hog["HOG_X"]["left_anchor"], by_hog["HOG_X"]["right_anchor"]), ("HOG_A", "HOG_B"))
            for absent in ("HOG_Z", "HOG_Q"):
                self.assertEqual((by_hog[absent]["chromosome"], by_hog[absent]["rank"]), ("", ""))
            with (output / "candidates.tsv").open() as handle:
                candidates = [row for row in csv.DictReader(handle, delimiter="\t") if row["hog"] == "HOG_X"]
            self.assertEqual(len(candidates), 2)
            self.assertEqual(json.loads(candidates[0]["supporting_accessions"]), ["acc1", "acc2"])
            stats = json.loads((output / "summary.json").read_text())
            self.assertEqual((stats["n_placed"], stats["n_unplaced"]), (6, 2))
            query = cli("locate", output / "coordinates.tsv", "HOG_Z", "HOG_X", cwd=root)
            self.assertEqual(query.returncode, 0, query.stderr)
            self.assertEqual([row["hog"] for row in csv.DictReader(query.stdout.splitlines(), delimiter="\t")],
                             ["HOG_Z", "HOG_X"])
            unknown = cli("locate", output / "coordinates.tsv", "HOG_UNSEEN", cwd=root)
            self.assertEqual((unknown.returncode, unknown.stdout), (2, ""))
            self.assertIn("HOG_UNSEEN", unknown.stderr)
            again = cli(*command, cwd=root)
            self.assertEqual(again.returncode, 2)
            self.assertIn("already exists", again.stderr)
            self.assertEqual(json.loads((output / "summary.json").read_text()), stats)

    def test_genome_wide_copy_count_includes_unplaced_scaffolds(self):
        loci = []
        for accession in ("A", "B"):
            loci.extend(GeneLocus(accession, h, h, "Chr01", i) for i, h in enumerate("ABC", 1))
        loci.append(GeneLocus("B", "copy", "B", None, None))
        records, _, summary = build_coordinates(loci)
        self.assertEqual([row["hog"] for row in records if row["core_anchor"]], ["A", "C"])
        self.assertEqual(summary["chromosomes"][0]["n_core_anchors"], 2)

    def test_a_missing_chromosome_does_not_create_a_panel_wide_anchor(self):
        records, _, summary = build_coordinates([
            GeneLocus("acc1", "g1", "A", "Chr01", 1),
            GeneLocus("acc2", "g2", "A", None, None),
        ])
        self.assertEqual(summary["chromosomes"][0]["n_core_anchors"], 0)
        self.assertIsNone(records[0]["chromosome"])
        self.assertEqual(records[0]["chromosome_hint"], "Chr01")

    def test_invalid_input_leaves_no_output(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            genes = root / "invalid.tsv"
            header, row, *_ = EXAMPLE.read_text().splitlines()
            genes.write_text(f"{header}\n{row}\n{row}\n")
            output = root / "invalid-result"
            result = cli("build", "--genes", genes, "--output-dir", output, cwd=root)
            self.assertEqual(result.returncode, 2)
            self.assertIn("Duplicate gene", result.stderr)
            self.assertFalse(output.exists())

    def test_report_includes_all_accessions_and_preserves_reverse_blocks(self):
        class ReportParser(HTMLParser):
            images = []

            def handle_starttag(self, tag, attrs):
                if tag == "img":
                    self.images.append(dict(attrs)["src"])

        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            genes = root / "loci.tsv"
            common = list(range(1, 23))
            inverted = common[:5] + list(reversed(common[5:17])) + common[17:]
            with genes.open("w", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(("accession", "gene", "hog", "chromosome", "position"))
                for acc, order in (("acc1", common), ("acc2", common), ("acc3&<tag>", inverted)):
                    for rank, marker in enumerate(order, 1):
                        writer.writerow((acc, f"gene{marker}", f"HOG{marker}", "Chr01", rank))
            output = root / "report"
            run = cli("build", "--genes", genes, "--output-dir", output, cwd=root)
            self.assertEqual(run.returncode, 0, run.stderr)
            html = (output / "report.html").read_text()
            self.assertIn("acc3&amp;&lt;tag&gt;", html)
            self.assertNotIn("acc3&<tag>", html)
            parser = ReportParser()
            parser.feed(html)
            self.assertEqual(parser.images, [
                "figures/chromosome_evidence.svg", "figures/cohort_collinearity.svg",
                "figures/accession-001.svg", "figures/accession-002.svg", "figures/accession-003.svg",
            ])
            for image in parser.images:
                ET.parse(output / image)
            cohort = (output / "figures/cohort_collinearity.svg").read_text()
            self.assertLess(cohort.index("Consensus</title>"), cohort.index("acc1</title>"))
            with (output / "collinearity.tsv").open() as handle:
                blocks = list(csv.DictReader(handle, delimiter="\t"))
            self.assertTrue(any(row["accession"] == "acc3&<tag>" and row["orientation"] == "-"
                                and row["highlighted"] == "True" for row in blocks))

            tables_only = root / "tables_only"
            run = cli("build", "--genes", genes, "--output-dir", tables_only, "--no-report", cwd=root)
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertEqual({path.name for path in tables_only.iterdir()},
                             {"coordinates.tsv", "candidates.tsv", "summary.json"})
            for path in tables_only.iterdir():
                self.assertEqual(path.read_bytes(), (output / path.name).read_bytes())


if __name__ == "__main__":
    unittest.main()
