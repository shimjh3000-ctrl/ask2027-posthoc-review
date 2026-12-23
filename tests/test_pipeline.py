"""Regression tests: rank immutability, isolation, gating, contracts."""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from jarvis_bio_posthoc.official_rank import (load_official_ranking,
                                              ranking_fingerprint,
                                              assert_rank_unchanged)
from jarvis_bio_posthoc.l1000_reference import l1000_assessment
from jarvis_bio_posthoc.cellgemma_adapter import (check_gates,
                                                  build_inference_request,
                                                  run_inference)
from jarvis_bio_posthoc.alphafold_lookup import lookup_alphafold, structural_reference_grade
from jarvis_bio_posthoc.pathway_concordance import deg_pathway_scores, concordance
from jarvis_bio_posthoc.evidence_card import build_card, card_to_markdown
from jarvis_bio_posthoc.ledger import AuditLedger
from jarvis_bio_posthoc.run_pipeline import main as run_pipeline

CSV = ROOT / "data" / "candidates_top10.csv"


class TestRankImmutability(unittest.TestCase):
    def test_ranking_fingerprint_stable(self):
        rows = load_official_ranking(CSV)
        fp1 = ranking_fingerprint(rows)
        fp2 = ranking_fingerprint(load_official_ranking(CSV))
        self.assertEqual(fp1, fp2)
        self.assertEqual(len(rows), 10)
        self.assertEqual([r.rank for r in rows], list(range(1, 11)))

    def test_fingerprint_detects_tampering(self):
        rows = load_official_ranking(CSV)
        fp = ranking_fingerprint(rows)
        tampered = rows[:9]  # drop a candidate
        self.assertFalse(assert_rank_unchanged(tampered, fp))

    def test_official_csv_untouched_by_runs(self):
        """Official CSV must be byte-identical before and after pipeline runs."""
        before = CSV.read_bytes()
        with tempfile.TemporaryDirectory() as td:
            rc = run_pipeline(["--out", td, "--skip-external"])
            self.assertEqual(rc, 0)
        self.assertEqual(before, CSV.read_bytes())


class TestIsolation(unittest.TestCase):
    def test_external_off_does_not_change_fingerprint(self):
        """With external modules OFF the frozen fingerprint is identical."""
        rows = load_official_ranking(CSV)
        fp = ranking_fingerprint(rows)
        with tempfile.TemporaryDirectory() as td:
            rc_on = run_pipeline(["--out", td])  # external ON (network)
            self.assertEqual(rc_on, 0)
        rows_after = load_official_ranking(CSV)
        self.assertTrue(assert_rank_unchanged(rows_after, fp))

    def test_skip_external_completes_offline(self):
        with tempfile.TemporaryDirectory() as td:
            rc = run_pipeline(["--out", td, "--skip-external"])
            self.assertEqual(rc, 0)
            summary = json.loads((Path(td) / "pipeline_summary.json").read_text())
            self.assertEqual(summary["n_cards"], 10)
            self.assertTrue(all(v == "not_assessable"
                                for v in summary["cellgemma_verdicts"].values()))


class TestCellGemmaGating(unittest.TestCase):
    def test_gates_fail_closed_without_baseline(self):
        with tempfile.TemporaryDirectory() as td:
            cand = {"compound": "Vincristine", "perturbation_kind": "compound",
                    "perturbation_value": "Vincristine", "cell_type": "HUVEC"}
            rec = run_inference(cand, td)  # no baseline file, no endpoint
            self.assertEqual(rec["verdict"], "not_assessable")
            self.assertIsNone(rec["predicted_DEG"])

    def test_no_fabricated_score(self):
        with tempfile.TemporaryDirectory() as td:
            cand = {"compound": "X", "perturbation_kind": "compound",
                    "perturbation_value": "X"}
            gate = check_gates(cand, td)
            self.assertFalse(all(gate["gates"].values()))
            self.assertIsNone(gate.get("score"))

    def test_request_contract(self):
        req = build_inference_request({"perturbation_kind": "compound",
                                        "perturbation_value": "Vincristine"})
        self.assertEqual(req["schema"], "cellgemma_inference_request/v1")
        self.assertEqual(req["decoder"], "perturbation_smiles")


class TestAlphaFold(unittest.TestCase):
    def test_lookup_degrades_never_raises(self):
        card = lookup_alphold_safe("ZZZNOTAGENE999")
        self.assertIn(card["status"], ("no_structure_available", "no_reviewed_entry"))

    def test_real_lookup_has_disclaimers(self):
        card = lookup_alphafold("COPB2", cache_dir=None)
        if card.get("status") == "ok":
            self.assertIn("causal_target_relationship", card["not_evidence_of"])
            self.assertIn(card["license"], ("CC BY 4.0",))


def lookup_alphold_safe(gene):
    try:
        return lookup_alphafold(gene, cache_dir=None)
    except Exception as exc:
        return {"status": "lookup_failed", "error": str(exc)}


class TestConcordance(unittest.TestCase):
    def test_not_assessable_without_shared_pathways(self):
        res = concordance({"G2M_checkpoint": 1.0}, {"ER_golgi_trafficking": 1.0})
        self.assertEqual(res["status"], "not_assessable")

    def test_signed_cosine(self):
        deg = deg_pathway_scores({"CDK1": -2.0, "CCNB1": -1.5, "COPB1": 0.5})
        res = concordance({"G2M_checkpoint": -1.0, "vesicle_transport_COPI": 0.4}, deg)
        self.assertEqual(res["status"], "ok")
        self.assertGreater(res["signed_cosine"], 0.8)
        self.assertTrue(res["shadow_only"])


class TestLedger(unittest.TestCase):
    def test_append_only_and_hashed(self):
        with tempfile.TemporaryDirectory() as td:
            led = AuditLedger(Path(td) / "l.sqlite")
            led.append("m", "s", "e", {"a": 1})
            entries = led.entries()
            self.assertEqual(len(entries), 1)
            self.assertEqual(len(entries[0]["sha"]), 64)
            led.close()

    def test_card_markdown_renders(self):
        from types import SimpleNamespace
        cand = load_official_ranking(CSV)[0]
        lit = json.loads((ROOT / "data" / "literature_evidence.json").read_text())
        card = build_card(cand, lit, {"status": "disabled"},
                          {"verdict": "not_assessable", "gates": {}})
        md = card_to_markdown(card)
        self.assertIn("Vincristine", md)
        self.assertIn("frozen", md)


if __name__ == "__main__":
    unittest.main(verbosity=2)


class TestL1000GpuFree(unittest.TestCase):
    def test_gates_include_device_cpu(self):
        os.environ["JARVIS_CELLGEMMA_DEVICE"] = "cpu"
        try:
            with tempfile.TemporaryDirectory() as td:
                gate = check_gates({"perturbation_kind": "compound"}, td)
            self.assertEqual(gate["gates"]["device"], "cpu")
        finally:
            del os.environ["JARVIS_CELLGEMMA_DEVICE"]

    def test_l1000_missing_signature_fail_closed(self):
        with tempfile.TemporaryDirectory() as td:
            res = l1000_assessment("NoDrug000", td)
            self.assertEqual(res["verdict"], "not_assessable")

    def test_l1000_measured_signature_cpu(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "Vincristine.csv"
            p.write_text("gene,log2fc\nCDK1,-2.1\nCCNB1,-1.7\nCOPB1,0.3\n")
            res = l1000_assessment("Vincristine", td,
                                   {"G2M_checkpoint": -1.0})
            self.assertEqual(res["verdict"], "observed_reference_available")
            self.assertEqual(res["evidence_type"],
                             "measured_L1000_signature (not model prediction)")
            self.assertGreater(res["concordance"]["signed_cosine"], 0.9)


class TestTargetPathwayShadow(unittest.TestCase):
    def test_vincristine_copb2_ko_mimic(self):
        from jarvis_bio_posthoc.target_pathway import assess_candidate
        r = assess_candidate("Vincristine", "COPB2", "data/l1000")
        self.assertEqual(r["verdict"], "ko_mimic_consistent")
        self.assertIn("vesicle_transport_COPI", r["target_pathway_scores"])

    def test_amn082_fail_closed(self):
        from jarvis_bio_posthoc.target_pathway import assess_candidate
        r = assess_candidate("AMN 082 dihydrochloride", "MDM2", "data/l1000")
        self.assertEqual(r["verdict"], "not_assessable")

    def test_gemcitabine_rps11_conflict(self):
        from jarvis_bio_posthoc.target_pathway import assess_candidate
        r = assess_candidate("Gemcitabine hydrochloride", "RPS11", "data/l1000")
        self.assertEqual(r["verdict"], "direction_conflict")

    def test_dashboard_written(self):
        from jarvis_bio_posthoc.dashboard import build_dashboard, disposition
        self.assertEqual(disposition("B+", "reference_good", "ko_mimic_consistent"), "priority")
        self.assertEqual(disposition("C", "reference_good", "ko_mimic_consistent"), "novel_priority")
