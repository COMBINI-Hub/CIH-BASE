import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path

import kge_ablation_v2
import kge_benchmark_v2


RELATION = "Microbe_disease_association"


class KgeV2PureFunctionTests(unittest.TestCase):
    def test_seed_parser_accepts_ranges_commas_and_deduplicates(self):
        self.assertEqual(
            kge_benchmark_v2.parse_seed_tokens(["38-40", "40,41", 42]),
            [38, 39, 40, 41, 42],
        )

    def test_summary_uses_sample_standard_deviation(self):
        result = kge_benchmark_v2.summarize([1.0, 2.0, 3.0])
        self.assertEqual(result["n"], 3)
        self.assertEqual(result["mean"], 2.0)
        self.assertEqual(result["sd"], 1.0)

    def test_exact_batch_planner_matches_requested_updates(self):
        batch_size = kge_ablation_v2.batch_size_for_exact_batches(16_546, 106)
        self.assertEqual(batch_size, 157)
        self.assertEqual(
            kge_ablation_v2.batches_per_epoch(16_546, batch_size),
            106,
        )

    def test_exact_batch_planner_rejects_unattainable_count(self):
        with self.assertRaisesRegex(ValueError, "No integer batch size"):
            kge_ablation_v2.batch_size_for_exact_batches(10, 6)

    def test_paired_difference_direction_is_full_minus_relation_only(self):
        result = kge_ablation_v2.paired_difference(
            {"MRR": 0.30}, {"MRR": 0.20}
        )
        self.assertAlmostEqual(result["MRR"]["absolute"], 0.10)
        self.assertAlmostEqual(result["MRR"]["relative_percent"], 50.0)


class KgeV2CheckOnlyCliTests(unittest.TestCase):
    def setUp(self):
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary_directory.name)
        self.triples = self.root / "triples.tsv"
        rows = [
            f"microbe_{index}\t{RELATION}\tdisease_{index % 4}"
            for index in range(20)
        ]
        self.triples.write_text("\n".join(rows) + "\n", encoding="utf-8")

    def tearDown(self):
        self.temporary_directory.cleanup()

    def capture_json(self, callable_, argv):
        stream = io.StringIO()
        with contextlib.redirect_stdout(stream):
            return_code = callable_(argv)
        self.assertEqual(return_code, 0)
        return json.loads(stream.getvalue())

    def test_benchmark_check_only_is_dependency_free_and_does_not_write(self):
        output = self.root / "benchmark_v2.json"
        report = self.capture_json(
            kge_benchmark_v2.main,
            [
                "--triples",
                str(self.triples),
                "--output",
                str(output),
                "--models",
                "DistMult",
                "--seeds",
                "38-42",
                "--relations",
                RELATION,
                "--check-only",
            ],
        )
        self.assertEqual(report["plan"]["training_seeds"], [38, 39, 40, 41, 42])
        self.assertEqual(report["input"]["triples"], 20)
        self.assertFalse(report["output_written"])
        self.assertFalse(output.exists())

    def test_ablation_check_only_is_dependency_free_and_does_not_write(self):
        output = self.root / "ablation_v2.json"
        report = self.capture_json(
            kge_ablation_v2.main,
            [
                "--triples",
                str(self.triples),
                "--output",
                str(output),
                "--models",
                "DistMult",
                "--seeds",
                "38-42",
                "--relation",
                RELATION,
                "--check-only",
            ],
        )
        self.assertEqual(report["plan"]["training_seeds"], [38, 39, 40, 41, 42])
        self.assertEqual(report["plan"]["target_relation_triples_before_split"], 20)
        self.assertFalse(report["output_written"])
        self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
