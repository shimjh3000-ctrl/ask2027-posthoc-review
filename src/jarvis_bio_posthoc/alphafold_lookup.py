"""AlphaFold DB structural reference lookup (post-hoc, non-causal).

Gene symbol -> UniProtKB reviewed human entry -> AlphaFold DB prediction.
Produces a *structural reference card*: model version, global pLDDT,
per-confidence fractions, and explicit non-evidence disclaimers.

This is reference material only. It never enters the official ASK scoring
path and cannot change the frozen ranking.
"""
from __future__ import annotations

import hashlib
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
ALPHAFOLD_API = "https://alphafold.ebi.ac.uk/api/prediction/{uniprot}"

LICENSE = {
    "alphafold_db": "CC BY 4.0",
    "alphafold_kinome": "CC BY-NC 4.0 (research_only — must stay isolated from commercial features)",
}

NOT_EVIDENCE_OF = [
    "drug_binding",
    "causal_target_relationship",
    "therapeutic_effect",
    "cell_viability_effect",
]


def _fetch_json(url: str, timeout: int = 30) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "JARVIS-Bio-Posthoc/0.1"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode())


def gene_to_uniprot(gene: str) -> dict:
    """Map a gene symbol to the reviewed human Swiss-Prot entry."""
    q = urllib.parse.urlencode({
        "query": f'gene:{gene} AND organism_id:9606 AND reviewed:true',
        "fields": "accession,gene_names,protein_name",
        "format": "json",
    })
    data = _fetch_json(f"{UNIPROT_SEARCH}?{q}")
    results = data.get("results", [])
    if not results:
        return {"gene": gene, "uniprot_id": None, "status": "no_reviewed_entry"}
    acc = results[0]["primaryAccession"]
    name = (results[0].get("proteinDescription", {})
            .get("recommendedName", {}).get("fullName", {}).get("value", ""))
    return {"gene": gene, "uniprot_id": acc, "protein_name": name, "status": "ok"}


def lookup_alphafold(gene: str, cache_dir: str | Path | None = None) -> dict:
    """Fetch the AlphaFold DB prediction for a gene's canonical human protein.

    Returns a structural reference card with provenance. Failures degrade to
    {'status': 'lookup_failed', ...} and NEVER raise into the caller's
    ranking path.
    """
    cache_path = None
    if cache_dir:
        cache_path = Path(cache_dir) / f"af_{gene}.json"
        if cache_path.exists():
            card = json.loads(cache_path.read_text())
            card["from_cache"] = True
            return card

    try:
        mapping = gene_to_uniprot(gene)
        if mapping["uniprot_id"] is None:
            card = {"gene": gene, "status": "no_structure_available"}
        else:
            pred = _fetch_json(ALPHAFOLD_API.format(uniprot=mapping["uniprot_id"]))
            if not pred:
                card = {"gene": gene, "status": "no_structure_available"}
            else:
                p = pred[0]
                card = {
                    "gene": gene,
                    "uniprot_id": mapping["uniprot_id"],
                    "protein_name": mapping.get("protein_name", ""),
                    "status": "ok",
                    "tool": p.get("toolUsed"),
                    "model_version": p.get("latestVersion"),
                    "model_created": p.get("modelCreatedDate"),
                    "global_plddt": p.get("globalMetricValue"),
                    "fraction_plddt_very_low": p.get("fractionPlddtVeryLow"),
                    "fraction_plddt_low": p.get("fractionPlddtLow"),
                    "fraction_plddt_confident": p.get("fractionPlddtConfident"),
                    "fraction_plddt_very_high": p.get("fractionPlddtVeryHigh"),
                    "pdb_url": p.get("pdbUrl"),
                    "license": LICENSE["alphafold_db"],
                    "not_evidence_of": NOT_EVIDENCE_OF,
                    "interpretation": (
                        "Structural reference only. Global pLDDT is local coordinate "
                        "confidence; it says nothing about drug binding, causal "
                        "targeting, or therapeutic effect."
                    ),
                }
    except Exception as exc:  # network/parse failure must degrade, never crash
        card = {"gene": gene, "status": "lookup_failed", "error": str(exc)}

    card["fetched_at"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    card["payload_sha256"] = hashlib.sha256(
        json.dumps(card, sort_keys=True).encode()).hexdigest()
    if cache_path is not None and card.get("status") == "ok":
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(card, indent=2))
    return card


def structural_reference_grade(card: dict) -> str:
    """Coarse interpretive grade for the evidence card."""
    if card.get("status") != "ok":
        return "unavailable"
    plddt = card.get("global_plddt") or 0
    if plddt >= 80:
        return "reference_good"
    if plddt >= 60:
        return "reference_moderate"
    return "reference_low_confidence"
