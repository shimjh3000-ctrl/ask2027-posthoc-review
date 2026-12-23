"""JARVIS-Bio post-hoc verification pipeline orchestrator.

Implements the agreed 7-step rollout inside one command:
  1. Load and freeze the official ASK image ranking (content hash).
  2. Attach AlphaFold + literature + gated CellGemma evidence per candidate.
  3. Run the isolation regression check (external modules off => identical
     frozen ranking fingerprint).
  4. Process all 10 candidate pairs.
  5. CellGemma inference only where gates pass (else `not_assessable`).
  6. Wet-lab plans + falsification criteria for the top 3.
  7. Append everything to the audit ledger.

Usage:
    python -m jarvis_bio_posthoc.run_pipeline \
        --candidates data/candidates_top10.csv \
        --baseline-dir data/baselines \
        --out results
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .alphafold_lookup import lookup_alphafold
from .cellgemma_adapter import check_gates, build_inference_request, run_inference
from .evidence_card import build_card, write_cards
from .l1000_reference import l1000_assessment
from .ledger import AuditLedger
from .official_rank import load_official_ranking, ranking_fingerprint, assert_rank_unchanged
from .wetlab_plan import build_plan, write_plans

PIPELINE_VERSION = "0.1.0"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", default="data/candidates_top10.csv")
    ap.add_argument("--literature", default="data/literature_evidence.json")
    ap.add_argument("--baseline-dir", default="data/baselines")
    ap.add_argument("--l1000-dir", default="data/l1000",
                    help="GPU-free measured L1000 signatures (GSE92742 exports).")
    ap.add_argument("--out", default="results")
    ap.add_argument("--top-n-wetlab", type=int, default=3)
    ap.add_argument("--skip-external", action="store_true",
                    help="Run with external modules OFF (isolation test).")
    args = ap.parse_args(argv)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    ledger = AuditLedger(out / "ledger.sqlite")

    # -- Step 1: freeze official ranking --------------------------------
    rows = load_official_ranking(args.candidates)
    fingerprint = ranking_fingerprint(rows)
    ledger.append("official_rank", "pipeline", "frozen",
                  {"n_candidates": len(rows), "fingerprint": fingerprint,
                   "source_csv": args.candidates})
    print(f"[1/7] Official ranking frozen: {len(rows)} pairs, "
          f"fingerprint {fingerprint[:12]}…")

    # -- Steps 2-5: evidence assembly -----------------------------------
    literature = json.loads(Path(args.literature).read_text(encoding="utf-8"))
    cards, cg_records = [], []
    for cand in rows:
        subject = f"{cand.compound}|{cand.gene}"
        if args.skip_external:
            af_card = {"gene": cand.gene, "status": "disabled"}
            cg = {"verdict": "not_assessable",
                  "gates": {"baseline_transcriptome": False,
                            "decoder_available": False,
                            "endpoint_configured": False}}
        else:
            af_card = lookup_alphafold(cand.gene, cache_dir=out / "af_cache")
            candidate_input = {
                "compound": cand.compound, "gene": cand.gene,
                "perturbation_kind": "compound",
                "perturbation_value": cand.compound,
                "cell_type": "HUVEC",
            }
            cg = run_inference(candidate_input, args.baseline_dir)
            if cg.get("predicted_DEG"):
                from .pathway_concordance import deg_pathway_scores
                cg["pathway_shadow_score"] = deg_pathway_scores(cg["predicted_DEG"])
            ledger.append("cellgemma", subject, cg["verdict"],
                          {"gates": cg.get("gates"),
                           "is_stub": cg.get("model") == "stub",
                           "n_deg": len(cg.get("predicted_DEG") or {})})
            if cg["verdict"] != "inference_ready":
                # GPU-free fallback: measured L1000 reference signature
                l1k = l1000_assessment(cand.compound, args.l1000_dir)
                cg.setdefault("fallback", l1k)
                ledger.append("l1000_reference", subject, l1k["verdict"],
                              {"evidence_type": l1k.get("evidence_type",
                                                       "not_assessable")})
        ledger.append("alphafold", subject, af_card.get("status", "?"),
                      {"uniprot": af_card.get("uniprot_id"),
                       "global_plddt": af_card.get("global_plddt")})
        cards.append(build_card(cand, literature, af_card, cg))
    card_paths = write_cards(cards, out / "evidence_cards")
    # GPU-free target-pathway shadow analysis + decision dashboard
    if not args.skip_external:
        from .dashboard import build_dashboard
        (out / "dashboard.md").write_text(build_dashboard(cards, args.l1000_dir),
                                          encoding="utf-8")
        ledger.append("dashboard", "pipeline", "written", {"n_cards": len(cards)})
    print(f"[2-5/7] Evidence cards written: {len(card_paths)} "
          f"(external modules {'OFF' if args.skip_external else 'ON'})")

    # -- Step 3b: isolation regression check ----------------------------
    rows_recheck = load_official_ranking(args.candidates)
    ok = assert_rank_unchanged(rows_recheck, fingerprint)
    ledger.append("isolation_check", "pipeline",
                  "pass" if ok else "FAIL",
                  {"fingerprint": fingerprint, "modules_off": args.skip_external})
    print(f"[3/7] Isolation check: {'PASS' if ok else 'FAIL'} "
          f"(frozen ranking unchanged)")
    if not ok:
        return 1

    # -- Step 6: wet-lab plans for top N --------------------------------
    plans = [build_plan(c) for c in cards[:args.top_n_wetlab]]
    plan_paths = write_plans(plans, out / "wetlab_plans")
    for p in plans:
        ledger.append("wetlab_plan", f"{p['candidate']['compound']}|{p['candidate']['gene']}",
                      "preregistered", {"arms": len(p["arms"]),
                                        "falsification_criteria": len(p["falsification_criteria"])})
    print(f"[6/7] Wet-lab plans written: {len(plan_paths)} (top {args.top_n_wetlab})")

    # -- Step 7: ledger summary -----------------------------------------
    summary = {
        "pipeline_version": PIPELINE_VERSION,
        "official_ranking_fingerprint": fingerprint,
        "n_cards": len(cards),
        "cellgemma_verdicts": {c["candidate"]["gene"]: c["transcriptional_hypothesis"]["verdict"] for c in cards},
        "alphafold_status": {c["candidate"]["gene"]: c["structural_reference"]["status"] for c in cards},
        "ledger_entries": len(ledger.entries()),
    }
    (out / "pipeline_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False))
    ledger.append("pipeline", "summary", "complete", summary)
    print(f"[7/7] Complete. Ledger entries: {summary['ledger_entries']}. "
          f"Summary -> {out / 'pipeline_summary.json'}")
    ledger.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
