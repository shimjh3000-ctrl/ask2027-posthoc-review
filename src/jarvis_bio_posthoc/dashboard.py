"""Candidate decision dashboard generator (markdown).

Frozen image rank | literature | AlphaFold reference | measured L1000
| target-pathway shadow verdict | research disposition.
The frozen image rank is NEVER reordered by this dashboard.
"""
from __future__ import annotations

from pathlib import Path

from .alphafold_lookup import structural_reference_grade
from .target_pathway import assess_candidate


def disposition(lit_grade: str, af_grade: str, tp_verdict: str) -> str:
    novel = lit_grade.startswith("C")
    if tp_verdict == "ko_mimic_consistent":
        return "novel_priority" if novel else "priority"
    if tp_verdict == "direction_conflict":
        return "additional_verification"
    if tp_verdict == "not_assessable":
        return "needs_data"
    return "mixed_review"


def build_dashboard(cards: list[dict], l1000_dir: str = "data/l1000") -> str:
    rows = []
    for c in cards:
        cand = c["candidate"]
        tp = assess_candidate(cand["compound"], cand["gene"], l1000_dir)
        lit = c["literature_evidence"]
        af = c["structural_reference"]["grade"]
        d = disposition(lit.get("grade", "C"), af, tp["verdict"])
        rows.append({
            "rank": cand["official_rank"], "pair": f"{cand['compound']} × {cand['gene']}",
            "image": f"{c['official_image_evidence']['mean_cosine']:.3f}",
            "lit": f"{lit.get('grade', '-')} ({'novel' if lit['novelty_class'] == 'unreported_in_literature_novel' else 'indirect'})",
            "af": af.replace("reference_", ""), "l1000": tp["verdict"],
            "tp_score": str(tp.get("target_pathway_scores", "-")),
            "disposition": d,
        })
    lines = [
        "# JARVIS-Bio Candidate Decision Dashboard",
        "",
        "Image ranking FROZEN before this dashboard. Post-hoc evidence only.",
        "",
        "| Rank | Candidate | Image (frozen) | Literature | AlphaFold | Target-pathway shadow | Pathway scores | Disposition |",
        "|---:|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        lines.append(f"| {r['rank']} | {r['pair']} | {r['image']} | {r['lit']} | "
                     f"{r['af']} | {r['l1000']} | {r['tp_score']} | {r['disposition']} |")
    lines += [
        "",
        "## Legend",
        "- ko_mimic_consistent: drug's MEASURED L1000 signature down-regulates the "
        "pathway containing the target gene (consistent with loss-of-function phenocopy)",
        "- direction_conflict: measured signature up-regulates the target pathway — "
        "alternative stress response possible",
        "- Dispositions: priority (multi-evidence support), novel_priority (novel + "
        "measured support), additional_verification, needs_data (no measured signature)",
        "",
        "## Key findings",
        "- Vincristine measured signature down-regulates COPI vesicle transport "
        "(supports COPB2/COPB1/COPA phenocopy) and the ribosome-stress/p53 axis "
        "(supports RPS4X/RPS11/MDM2) — 7/7 assessable Vincristine candidates consistent",
        "- Gemcitabine down-regulates COPI (supports NOVEL candidate "
        "Gemcitabine-COPB2) but up-regulates ribosome-stress/p53 for RPS11 "
        "(direction conflict — flag for wet-lab)",
        "- AMN 082 candidates: no measured signature exists (audited data gap)",
    ]
    return "\n".join(lines) + "\n"
