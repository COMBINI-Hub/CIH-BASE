import csv
import hashlib
import json
import re
import unittest
from pathlib import Path

import ctgov_benchmark as benchmark_builder


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "kge_eval" / "ctgov_raw_v3.json"
BENCHMARK = ROOT / "kge_eval" / "ctgov_benchmark_v3.json"
AUDIT = ROOT / "kge_eval" / "ctgov_mapping_audit_v3.tsv"
CATALOG = ROOT / "kge_eval" / "ctgov_mapping_catalog_v3.tsv"
TRIPLES = ROOT / "kge_eval" / "all_triples.tsv"
BUILDER = ROOT / "ctgov_benchmark.py"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


class MappingPolicyTests(unittest.TestCase):
    def setUp(self):
        self.node_type = {
            "http://purl.obolibrary.org/obo/CHEBI_1": "chemical",
            "CHEMICAL:2": "chemical",
            "SUPPLEMENT:1": "supplement",
            "SUPPLEMENT:2": "supplement",
        }

    def test_preferred_canonical_choice_does_not_use_graph_degree(self):
        preferred = {
            "curcumin": {
                "http://purl.obolibrary.org/obo/CHEBI_1",
                "SUPPLEMENT:1",
            }
        }
        result = benchmark_builder.map_intervention(
            "Curcumin", preferred, {}, self.node_type
        )
        self.assertEqual(
            "http://purl.obolibrary.org/obo/CHEBI_1", result["mapped_id"]
        )
        self.assertEqual("preferred_unique_chebi", result["mapping_rule"])

    def test_unresolved_ambiguity_is_excluded(self):
        preferred = {"cranberry": {"SUPPLEMENT:1", "SUPPLEMENT:2"}}
        result = benchmark_builder.map_intervention(
            "Cranberry", preferred, {}, self.node_type
        )
        self.assertIsNone(result["mapped_id"])
        self.assertEqual("preferred_ambiguous_supplement", result["mapping_rule"])

    def test_placebo_and_combination_labels_are_excluded(self):
        preferred = {
            "water": {"http://purl.obolibrary.org/obo/CHEBI_1"},
            "curcumin placebo": {"http://purl.obolibrary.org/obo/CHEBI_1"},
        }
        placebo = benchmark_builder.map_intervention(
            "Curcumin placebo", preferred, {}, self.node_type
        )
        combination = benchmark_builder.map_intervention(
            "Curcumin + piperine", preferred, {}, self.node_type
        )
        self.assertEqual("excluded_placebo_or_control", placebo["mapping_rule"])
        self.assertEqual("excluded_multi_component", combination["mapping_rule"])


@unittest.skipUnless(
    RAW.exists() and BENCHMARK.exists() and AUDIT.exists() and CATALOG.exists(),
    "Generated v3 benchmark artifacts are not present.",
)
class GeneratedArtifactTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = json.loads(RAW.read_text(encoding="utf-8"))
        cls.benchmark = json.loads(BENCHMARK.read_text(encoding="utf-8"))

    def test_raw_records_have_unique_nct_ids(self):
        nct_ids = [trial["nct_id"] for trial in self.raw["trials"]]
        self.assertEqual(len(nct_ids), len(set(nct_ids)))
        self.assertTrue(all(re.fullmatch(r"NCT\d{8}", value) for value in nct_ids))

    def test_manifest_hashes_match_inputs(self):
        meta = self.benchmark["_meta"]
        self.assertEqual(sha256(RAW), meta["raw_sha256"])
        self.assertEqual(sha256(CATALOG), meta["mapping_catalog_sha256"])
        self.assertEqual(sha256(TRIPLES), meta["triples_sha256"])
        self.assertEqual(sha256(BUILDER), meta["builder_sha256"])

    def test_mapping_catalog_has_unique_typed_ids(self):
        with CATALOG.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        identifiers = [row["id"] for row in rows]
        self.assertEqual(len(identifiers), len(set(identifiers)))
        self.assertEqual(
            {"chemical", "disease", "supplement"},
            {row["node_type"] for row in rows},
        )

    def test_every_pair_has_traceable_trial_support(self):
        raw_nct_ids = {trial["nct_id"] for trial in self.raw["trials"]}
        for record in self.benchmark["records"]:
            self.assertGreater(record["trial_count"], 0)
            self.assertEqual(record["trial_count"], len(record["nct_ids"]))
            self.assertTrue(set(record["nct_ids"]) <= raw_nct_ids)

    def test_pair_counts_reconcile(self):
        records = self.benchmark["records"]
        held_out = {tuple(pair) for pair in self.benchmark["held_out"]}
        in_graph = {tuple(pair) for pair in self.benchmark["in_graph"]}
        self.assertFalse(held_out & in_graph)
        self.assertEqual(len(records), len(held_out) + len(in_graph))
        self.assertEqual(
            held_out,
            {
                (record["substance_id"], record["disease_id"])
                for record in records
                if record["held_out"]
            },
        )

    def test_held_out_pairs_are_absent_as_direct_edges(self):
        held_out = {tuple(pair) for pair in self.benchmark["held_out"]}
        overlap = set()
        with TRIPLES.open(encoding="utf-8") as handle:
            for line in handle:
                head, _relation, tail = line.rstrip("\n").split("\t")
                if (head, tail) in held_out:
                    overlap.add((head, tail))
                if (tail, head) in held_out:
                    overlap.add((tail, head))
        self.assertEqual(set(), overlap)

    def test_audit_mapped_ids_follow_accepted_rules(self):
        with AUDIT.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertTrue(rows)
        for row in rows:
            accepted = "_unique_" in row["mapping_rule"]
            self.assertEqual(bool(row["mapped_id"]), accepted)


if __name__ == "__main__":
    unittest.main()
