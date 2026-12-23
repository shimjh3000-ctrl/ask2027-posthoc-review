"""Pathway-level concordance between image phenotype and predicted DEGs.

Shared intermediate representation: signed pathway scores.
  - image side: morphology-associated pathway score (from the image embedding
    phenotype annotation, when available)
  - CellGemma side: GSEA/GSVA-style pathway score of the predicted DEGs

Shadow mode only: the resulting concordance is recorded and reported but is
NEVER mixed into the official frozen ranking until independent observational
validation justifies promotion (documented promotion gate in policy file).
"""
from __future__ import annotations

import math

# minimal curated pathway sets (Hallmark-style, illustrative core genes)
PATHWAYS = {
    "G2M_checkpoint": {"CDK1", "CCNB1", "CCNB2", "CDC20", "CDC25C", "AURKB", "BUB1", "TOP2A"},
    "E2F_targets": {"E2F1", "E2F2", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "PCNA", "TYMS"},
    "ribosome_stress_p53": {"MDM2", "RPL11", "RPL5", "CDKN1A", "TP53", "RPS11", "RPS4X"},
    "vesicle_transport_COPI": {"COPB1", "COPB2", "COPA", "COPG1", "ARCN1", "SEC23A"},
    "ER_golgi_trafficking": {"RAB5A", "RAB7A", "SEC31A", "TANGO1", "GORASP2"},
}


def deg_pathway_scores(predicted_deg: dict[str, float]) -> dict[str, float]:
    """Signed pathway score from a {gene: log2fc} dictionary."""
    scores = {}
    for name, genes in PATHWAYS.items():
        hits = [(g, predicted_deg[g]) for g in genes if g in predicted_deg]
        if not hits:
            scores[name] = float("nan")
            continue
        mean_fc = sum(fc for _, fc in hits) / len(hits)
        scores[name] = mean_fc  # simple signed mean; GSEA/GSVA in full build
    return scores


def concordance(image_scores: dict[str, float],
                deg_scores: dict[str, float]) -> dict:
    """Signed cosine + directional agreement across shared pathways."""
    shared = [p for p in image_scores if p in deg_scores
              and not math.isnan(deg_scores.get(p, float("nan")))]
    if not shared:
        return {"status": "not_assessable", "shared_pathways": 0}
    dot = sum(image_scores[p] * deg_scores[p] for p in shared)
    ni = math.sqrt(sum(image_scores[p] ** 2 for p in shared))
    nd = math.sqrt(sum(deg_scores[p] ** 2 for p in shared))
    cos = dot / (ni * nd) if ni and nd else 0.0
    agree = sum(1 for p in shared
                if image_scores[p] * deg_scores[p] > 0) / len(shared)
    return {
        "status": "ok",
        "shared_pathways": len(shared),
        "signed_cosine": round(cos, 4),
        "directional_agreement": round(agree, 4),
        "shadow_only": True,
    }
