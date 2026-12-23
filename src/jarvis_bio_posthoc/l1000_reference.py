"""GPU-free transcriptional evidence: LINCS L1000 observed reference signatures.

Instead of running a 14.4 GiB model, use OBSERVED perturbation signatures
from the public LINCS/CMap L1000 corpus (GEO GSE92742 level-5 signatures,
CPU-only, no model weights). This is measured data, not a prediction —
it is graded as a separate, arguably stronger evidence stream.

Contract: the user places per-compound signature files (CSV/TSV of
`gene,log2fc` landmark genes, e.g. from GSE92742 or clue.io export) into
`data/l1000/<compound>.csv`. This module reads them, computes pathway
scores, and feeds the existing concordance machinery — CPU only, no GPU,
no endpoint, no model download.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from .pathway_concordance import deg_pathway_scores, concordance


def load_signature(compound: str, l1000_dir: str | Path) -> dict | None:
    """Load a measured L1000 signature {gene: log2fc}; None if absent."""
    base = Path(l1000_dir) / compound
    for suffix in (".csv", ".tsv", ".txt"):
        p = base.with_name(base.name + suffix)
        if p.exists():
            sig = {}
            delim = "," if suffix == ".csv" else "\t"
            with open(p, newline="", encoding="utf-8") as fh:
                for row in csv.reader(fh, delimiter=delim):
                    if len(row) >= 2 and row[0] and row[0] != "gene":
                        try:
                            sig[row[0].upper()] = float(row[1])
                        except ValueError:
                            continue
            return sig or None
    return None


def l1000_assessment(compound: str, l1000_dir: str | Path,
                     image_pathway_scores: dict | None = None) -> dict:
    """GPU-free transcriptional assessment from observed L1000 data."""
    sig = load_signature(compound, l1000_dir)
    if sig is None:
        audit = None
        audit_path = Path(l1000_dir) / "signature_search_audit.json"
        if audit_path.exists():
            audit = json.loads(audit_path.read_text(encoding="utf-8")) \
                .get("compounds", {}).get(compound)
        result = {
            "module": "l1000_reference",
            "compound": compound,
            "verdict": "not_assessable",
            "reason": "No measured L1000 signature file for this compound "
                      f"in {l1000_dir} — no score fabricated.",
        }
        if audit:
            result["search_audit"] = audit
            result["reason"] = ("Systematic repository search found NO measured "
                                "perturbation signature for this compound "
                                "(LINCS L1000, GEO, ArrayExpress). No proxy "
                                "compound was substituted. Verdict is an "
                                "audited data gap, not a missing lookup.")
        return result
    scores = deg_pathway_scores(sig)
    result = {
        "module": "l1000_reference",
        "compound": compound,
        "verdict": "observed_reference_available",
        "evidence_type": "measured_L1000_signature (not model prediction)",
        "n_landmark_genes": len(sig),
        "pathway_scores": {k: v for k, v in scores.items()
                           if v == v},  # drop NaN
    }
    if image_pathway_scores:
        result["concordance"] = concordance(image_pathway_scores, scores)
    return result
