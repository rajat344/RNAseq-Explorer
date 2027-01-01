import csv
import unittest
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
COUNTS_FILE = ROOT / "data" / "processed" / "counts.csv"
METADATA_FILE = ROOT / "metadata" / "samples.csv"


class ProjectInputTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with METADATA_FILE.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            cls.metadata = list(reader)
            cls.metadata_columns = set(reader.fieldnames or [])

        with COUNTS_FILE.open(newline="", encoding="utf-8") as handle:
            reader = csv.reader(handle)
            cls.count_headers = next(reader)
            cls.count_rows = list(reader)

    def test_metadata_has_required_columns(self):
        required = {
            "sample",
            "geo_accession",
            "donor",
            "microenvironment",
            "treatment",
        }
        self.assertTrue(required.issubset(self.metadata_columns))

    def test_required_metadata_values_are_present(self):
        required = (
            "sample",
            "geo_accession",
            "donor",
            "microenvironment",
            "treatment",
        )
        for row_number, row in enumerate(self.metadata, start=2):
            for column in required:
                self.assertTrue(
                    row[column].strip(),
                    msg=f"Blank {column} value at metadata row {row_number}",
                )

    def test_count_rows_match_header_width(self):
        expected_width = len(self.count_headers)
        for row_number, row in enumerate(self.count_rows, start=2):
            self.assertEqual(
                len(row),
                expected_width,
                msg=f"Unexpected number of fields at count row {row_number}",
            )

    def test_metadata_has_unique_samples(self):
        samples = [row["sample"] for row in self.metadata]
        self.assertEqual(len(samples), len(set(samples)))

    def test_count_matrix_matches_metadata_samples(self):
        self.assertIn("gene_id", self.count_headers)
        count_samples = {
            name.removesuffix("_count")
            for name in self.count_headers
            if name != "gene_id"
        }
        metadata_samples = {row["sample"] for row in self.metadata}
        self.assertEqual(count_samples, metadata_samples)
        self.assertEqual(len(count_samples), 36)

    def test_count_matrix_has_unique_gene_ids(self):
        gene_ids = [row[0] for row in self.count_rows]
        self.assertEqual(len(gene_ids), len(set(gene_ids)))
        self.assertTrue(all(gene_ids))

    def test_counts_are_nonnegative_integers(self):
        for row_number, row in enumerate(self.count_rows, start=2):
            for value in row[1:]:
                count = int(value)
                self.assertGreaterEqual(
                    count,
                    0,
                    msg=f"Negative count at CSV row {row_number}",
                )

    def test_expected_microenvironment_treatments_are_present(self):
        expected = {
            "Microenvironment_1": {
                "Control",
                "5-FU",
                "Oxaliplatin",
            },
            "Microenvironment_2": {
                "Control",
                "5-FU",
                "Oxaliplatin",
            },
            "Microenvironment_3": {
                "Control",
                "Immunotherapy",
                "Chemotherapy + Immunotherapy",
            },
        }

        observed = {}
        for row in self.metadata:
            observed.setdefault(row["microenvironment"], set()).add(
                row["treatment"]
            )

        self.assertEqual(observed, expected)

    def test_expected_donor_count(self):
        donors = {row["donor"] for row in self.metadata}
        self.assertEqual(len(donors), 4)

    def test_each_donor_has_one_sample_per_treatment_and_environment(self):
        combinations = Counter(
            (
                row["donor"],
                row["microenvironment"],
                row["treatment"],
            )
            for row in self.metadata
        )
        self.assertTrue(combinations)
        self.assertTrue(all(value == 1 for value in combinations.values()))

        donors = {row["donor"] for row in self.metadata}
        environments = {row["microenvironment"] for row in self.metadata}
        treatments_by_environment = {
            environment: {
                row["treatment"]
                for row in self.metadata
                if row["microenvironment"] == environment
            }
            for environment in environments
        }

        for donor in donors:
            for environment in environments:
                for treatment in treatments_by_environment[environment]:
                    self.assertEqual(
                        combinations[(donor, environment, treatment)],
                        1,
                    )


if __name__ == "__main__":
    unittest.main()
