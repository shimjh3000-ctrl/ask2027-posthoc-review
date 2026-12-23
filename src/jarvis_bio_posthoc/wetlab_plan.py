"""Wet-lab experiment plan generator for top post-hoc candidates.

For the top-N candidates (default 3) by frozen rank, generate a falsifiable
experiment plan: arms, controls, timepoints, readouts, success criteria and
falsification criteria. Generated from the evidence card — never re-ranks.
"""
from __future__ import annotations

import json
from pathlib import Path


def falsification_criteria(compound: str, gene: str) -> list[str]:
    """Pair-level falsification predictions (adapted from evidence cards)."""
    return [
        f"Removing {gene} (CRISPR KO / siRNA) does not shift the {compound} "
        f"phenotype embedding toward the combined-treatment position -> "
        f"phenotypic similarity is non-specific stress, weakening the "
        f"{compound}-{gene} link.",
        f"An unrelated perturbation reproducing the same morphology (e.g. "
        f"general cytotoxicity) shows equal similarity to {gene} KO -> "
        f"shared-stress alternative explanation supported.",
        f"{compound} effect persists unchanged in {gene}-depleted cells -> "
        f"no epistatic interaction; indirect co-phenotype only.",
    ]


def build_plan(card: dict) -> dict:
    c = card["candidate"]
    compound, gene = c["compound"], c["gene"]
    return {
        "schema": "jarvis_wetlab_plan/v1",
        "candidate": {"compound": compound, "gene": gene,
                      "official_rank": c["official_rank"]},
        "arms": [
            {"arm": "vehicle_control", "description": "DMSO vehicle, wild type"},
            {"arm": "drug_only", "description": f"{compound} dose-response, >=4 concentrations"},
            {"arm": "gene_only", "description": f"{gene} CRISPR KO / siRNA depletion"},
            {"arm": "combined", "description": f"{compound} + {gene} depletion"},
            {"arm": "rescue", "description": f"{gene} re-expression in KO background (if feasible)"},
        ],
        "timepoints": ["24 h", "48 h", "72 h"],
        "readouts": [
            "Cell Painting morphology + embedding distance to frozen profiles",
            "Viability (CellTiter-Glo) for cytotoxicity deconfounding",
            "qPCR / immunoblot of pathway marker genes",
        ],
        "success_criteria": [
            f"{compound} and {gene} depletion embeddings move in the same "
            f"direction from control (cosine > null 95th percentile)",
            f"Combined arm is not additive-with-toxicity only "
            f"(interaction term significant after viability correction)",
        ],
        "falsification_criteria": falsification_criteria(compound, gene),
        "preregistration_note": (
            "Freeze this plan and criteria BEFORE data collection; register "
            "in the audit ledger; results feed back into the ledger, not "
            "into the frozen ASK ranking."
        ),
    }


def write_plans(plans: list[dict], out_dir: str | Path) -> list[Path]:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = []
    for plan in plans:
        c = plan["candidate"]
        p = out / f"wetlab_rank{c['official_rank']:02d}_{c['gene']}.json"
        p.write_text(json.dumps(plan, indent=2, ensure_ascii=False))
        paths.append(p)
    return paths
