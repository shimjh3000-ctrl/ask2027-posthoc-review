"""Integrated evidence card generator.

Merges four separated evidence streams for each frozen candidate:
  1. Official image pipeline score (frozen, immutable)
  2. Literature evidence (curated post-ranking review)
  3. AlphaFold structural reference (lookup, non-causal)
  4. CellGemma transcriptional hypothesis (gated; `not_assessable` allowed)

The card states what is observed vs predicted vs unverified, and never
re-ranks the official candidates. Outputs JSON + Markdown.
"""
from __future__ import annotations

import json
from pathlib import Path

from .alphafold_lookup import structural_reference_grade
from .cellgemma_adapter import check_gates, build_inference_request
from .official_rank import Candidate


def build_card(cand: Candidate, literature: dict, af_card: dict,
               cg_record: dict) -> dict:
    key = f"{cand.compound}|{cand.gene}"
    lit = literature["pairs"].get(key, {"grade": "unreviewed", "mechanism": ""})
    novelty = ("direct_evidence" if key in literature["novelty_classes"]["direct_evidence"]
               else "pathway_level_indirect" if key in literature["novelty_classes"]["pathway_level_indirect"]
               else "unreported_in_literature_novel" if key in literature["novelty_classes"]["unreported_in_literature_novel"]
               else "unclassified")
    return {
        "schema": "jarvis_bio_evidence_card/v1",
        "candidate": {"compound": cand.compound, "gene": cand.gene, "official_rank": cand.rank},
        "official_image_evidence": {
            "mean_cosine": round(cand.mean_cosine, 4),
            "dose_consistency": cand.dose_consistency,
            "max_conc_cosine": round(cand.max_conc_cosine, 4),
            "n_concentrations": cand.n_concentrations,
            "frozen": True,
        },
        "literature_evidence": {**lit, "novelty_class": novelty,
                                "reviewed_post_ranking": True},
        "structural_reference": {
            "status": af_card.get("status"),
            "uniprot_id": af_card.get("uniprot_id"),
            "global_plddt": af_card.get("global_plddt"),
            "model_version": af_card.get("model_version"),
            "grade": structural_reference_grade(af_card),
            "is_evidence_of_binding_or_efficacy": False,
        },
        "transcriptional_hypothesis": {
            "module": "CellGemma",
            "verdict": cg_record.get("verdict", "not_assessable"),
            "gates": cg_record.get("gates"),
            "predicted_DEG": cg_record.get("predicted_DEG"),
            "pathway_shadow_score": cg_record.get("pathway_shadow_score"),
            "gpu_free_fallback": cg_record.get("fallback"),
        },
        "separation_statement": (
            "Image ranking frozen before this card. External modules are "
            "post-hoc and one-directional; disabling them cannot change the "
            "official score or rank."
        ),
    }


def card_to_markdown(card: dict) -> str:
    c = card["candidate"]
    ie = card["official_image_evidence"]
    lit = card["literature_evidence"]
    sr = card["structural_reference"]
    th = card["transcriptional_hypothesis"]
    lines = [
        f"# Evidence Card — {c['compound']} × {c['gene']} (official rank {c['official_rank']})",
        "",
        f"**Official image score (frozen):** mean cosine {ie['mean_cosine']} · "
        f"dose consistency {ie['dose_consistency']:.0%} · max conc {ie['max_conc_cosine']}",
        "",
        f"**Literature:** grade {lit.get('grade')} · novelty class `{lit['novelty_class']}`",
        f"- {lit.get('mechanism', '')}",
        "",
        f"**AlphaFold structural reference:** {sr['grade']}"
        + (f" · UniProt {sr['uniprot_id']} · global pLDDT {sr['global_plddt']} "
           f"(v{sr['model_version']})" if sr["status"] == "ok" else " · unavailable"),
        "- Structure confidence is NOT evidence of drug binding, causal "
        "targeting, or efficacy.",
        "",
        f"**CellGemma transcriptional hypothesis:** `{th['verdict']}`",
        "- " + ("Predicted DEGs recorded; pathway concordance computed as "
                 "shadow score only." if th["verdict"] == "inference_ready"
                else "Baseline transcriptome / decoder / GPU endpoint not "
                     "available for this candidate — no score fabricated."),
        f"**GPU-free measured L1000 reference:** "
        + (f"`{th['gpu_free_fallback']['verdict']}` — "
           f"{th['gpu_free_fallback'].get('n_landmark_genes', 0)} genes; "
           "pathway scores from MEASURED LINCS L1000 signatures (observed "
           "data, not model prediction)."
           if th.get("gpu_free_fallback")
           else "no measured signature available — not assessable."),
        "",
        f"**Separation:** {card['separation_statement']}",
    ]
    return "\n".join(lines) + "\n"


def write_cards(cards: list[dict], out_dir: str | Path) -> list[Path]:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = []
    for card in cards:
        c = card["candidate"]
        slug = f"rank{card['candidate']['official_rank']:02d}_{c['gene']}"
        jpath = out / f"{slug}.json"
        jpath.write_text(json.dumps(card, indent=2, ensure_ascii=False))
        (out / f"{slug}.md").write_text(
            card_to_markdown(card), encoding="utf-8")
        paths.append(jpath)
    return paths
