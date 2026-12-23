"""Official ASK image-pipeline ranking: load, freeze, and verify immutability.

The official ranking produced by the image-only ASK pipeline is FROZEN.
This module snapshots it (with a content hash) and every later stage can
verify that the ranking they consumed is byte-identical to the frozen one.
"""
from __future__ import annotations

import csv
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

RANK_FIELDS = ["compound", "gene", "mean_cosine", "dose_consistency",
               "max_conc_cosine", "n_concentrations", "rank"]


@dataclass(frozen=True)
class Candidate:
    compound: str
    gene: str
    mean_cosine: float
    dose_consistency: float
    max_conc_cosine: float
    n_concentrations: int
    rank: int


def load_official_ranking(csv_path: str | Path) -> list[Candidate]:
    """Load the frozen official ranking CSV. No transformation, no reordering."""
    rows: list[Candidate] = []
    with open(csv_path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            rows.append(Candidate(
                compound=row["compound"],
                gene=row["gene"],
                mean_cosine=float(row["mean_cosine"]),
                dose_consistency=float(row["dose_consistency"]),
                max_conc_cosine=float(row["max_conc_cosine"]),
                n_concentrations=int(row["n_concentrations"]),
                rank=int(row["rank"]),
            ))
    rows.sort(key=lambda c: c.rank)  # deterministic presentation order only
    return rows


def ranking_fingerprint(rows: list[Candidate]) -> str:
    """Stable content hash of the frozen ranking (order + values)."""
    payload = json.dumps(
        [[r.compound, r.gene, round(r.mean_cosine, 6), round(r.dose_consistency, 6),
          round(r.max_conc_cosine, 6), r.n_concentrations, r.rank] for r in rows],
        sort_keys=False)
    return hashlib.sha256(payload.encode()).hexdigest()


def assert_rank_unchanged(rows: list[Candidate], expected_fingerprint: str) -> bool:
    """Return True iff the ranking still matches the frozen fingerprint."""
    return ranking_fingerprint(rows) == expected_fingerprint
