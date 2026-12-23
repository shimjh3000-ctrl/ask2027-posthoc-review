"""Target-pathway shadow analysis (CPU-only, measured data).

For each frozen candidate (drug D, gene G):
  1. Find the curated pathways containing G.
  2. Read the MEASURED L1000 signature of D and its pathway scores.
  3. KO-mimic logic: if D's measured signature DOWN-regulates a pathway
     that contains G, that is directionally consistent with a loss-of-function
     phenocopy (CRISPR KO removes G). An UP-regulation is flagged as a
     direction conflict (alternative stress response).

Shadow only: never affects the frozen ranking. `not_assessable` when no
measured signature exists for D.
"""
from __future__ import annotations

from .l1000_reference import l1000_assessment
from .pathway_concordance import PATHWAYS

_GENE_PATHWAYS: dict[str, list[str]] = {}
for _p, _gs in PATHWAYS.items():
    for _g in _gs:
        _GENE_PATHWAYS.setdefault(_g, []).append(_p)


def assess_candidate(compound: str, gene: str,
                     l1000_dir: str = "data/l1000") -> dict:
    res = l1000_assessment(compound, l1000_dir)
    gene_pathways = _GENE_PATHWAYS.get(gene, [])
    out = {
        "compound": compound, "gene": gene,
        "gene_pathways": gene_pathways,
        "module": "target_pathway_shadow",
    }
    if res["verdict"] != "observed_reference_available":
        out.update({"verdict": "not_assessable",
                    "reason": f"no measured signature for {compound}"})
        return out
    scores = res["pathway_scores"]
    target = {p: scores[p] for p in gene_pathways if p in scores}
    if not target:
        out.update({"verdict": "not_assessable",
                    "reason": f"no curated pathway score available for {gene}"})
        return out
    # KO-mimic directional logic (shadow interpretation)
    consistent = [p for p, v in target.items() if v < 0]
    conflicting = [p for p, v in target.items() if v > 0]
    out.update({
        "verdict": "ko_mimic_consistent" if consistent and not conflicting
                   else "direction_conflict" if conflicting and not consistent
                   else "mixed",
        "target_pathway_scores": target,
        "consistent_pathways": consistent,
        "conflicting_pathways": conflicting,
        "evidence_type": "measured_L1000 (observed, not prediction)",
        "shadow_only": True,
    })
    return out
