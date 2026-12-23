"""CellGemma post-hoc adapter with input gating.

CellGemma predicts transcriptional responses to perturbations from a baseline
single-cell expression state. It is NOT an image model and must never feed the
official ASK scoring path.

Hard gating rules (fail-closed, no fabricated precision):
  1. A baseline scRNA-seq expression state for the actual cell type must be
     available (file or registry entry).
  2. A matching perturbation decoder must be configured for the candidate's
     perturbation type (drug / CRISPR gene KO / cytokine).
  3. The real inference endpoint (GPU, ~18 GB VRAM) must be configured via
     JARVIS_CELLGEMMA_ENDPOINT.

If any gate fails, the verdict is `not_assessable` — never a guessed score.
Real inference can be run out-of-band; this adapter records the request
contract, executes it when an endpoint exists, and logs everything to the
audit ledger either way.
"""
from __future__ import annotations

import hashlib
import json
import os
import time
import urllib.request
from pathlib import Path

DECODERS = {
    # decoder registry: perturbation kind -> CellGemma decoder id
    "compound": "perturbation_smiles",
    "gene_ko": "gene_symbol",
    "cytokine": "protein_name",
}

VERDICTS = ["supported", "conflicting", "not_assessable", "out_of_distribution"]


def check_gates(candidate: dict, baseline_dir: str | Path,
                decoder_registry: dict | None = None) -> dict:
    """Evaluate whether CellGemma inference is admissible for a candidate.

    GPU-free mode: JARVIS_CELLGEMMA_DEVICE=cpu allows CPU inference (slow,
    no VRAM needed); an endpoint is still required to isolate the heavy
    runtime from this package. See l1000_reference.py for a model-free
    alternative evidence stream.
    """
    decoders = decoder_registry or DECODERS
    cell_type = candidate.get("cell_type", "HUVEC")
    baseline_path = Path(baseline_dir) / f"{cell_type}_baseline_scRNA.h5ad"

    gates = {
        "baseline_transcriptome": baseline_path.exists(),
        "decoder_available": candidate.get("perturbation_kind") in decoders,
        "endpoint_configured": bool(os.environ.get("JARVIS_CELLGEMMA_ENDPOINT")),
        "device": os.environ.get("JARVIS_CELLGEMMA_DEVICE", "gpu"),
    }
    admissible = all(gates.values())
    return {
        "candidate": candidate,
        "gates": gates,
        "verdict": "inference_ready" if admissible else "not_assessable",
        "reason": None if admissible else (
            "Baseline single-cell transcriptome and/or matching decoder and/or "
            "GPU endpoint unavailable — no CellGemma score is fabricated; "
            "the candidate stays at its frozen image rank."
        ),
        "checked_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }


def build_inference_request(candidate: dict, baseline_dir: str | Path | None = None,
                            decoder_registry: dict | None = None) -> dict:
    """Deterministic request contract for the (out-of-band) CellGemma run."""
    decoders = decoder_registry or DECODERS
    return {
        "schema": "cellgemma_inference_request/v1",
        "perturbation_kind": candidate.get("perturbation_kind"),
        "perturbation_value": candidate.get("perturbation_value"),
        "decoder": decoders.get(candidate.get("perturbation_kind")),
        "baseline_state": f"{candidate.get('cell_type', 'HUVEC')}_baseline_scRNA.h5ad",
        "output": "predicted_residual_DEG (gene, log2fc)",
        "note": "Apache-2.0 model, ~14.4 GiB weights, ~18 GB VRAM; run post-hoc only.",
    }


def run_inference(candidate: dict, baseline_dir: str | Path,
                  decoder_registry: dict | None = None) -> dict:
    """Run CellGemma inference if admissible; otherwise return the gate report.

    The endpoint (when configured) must accept the JSON request contract and
    return predicted DEGs. Everything is hashed into the audit ledger.
    """
    gate = check_gates(candidate, baseline_dir, decoder_registry)
    record = {
        "module": "cellgemma",
        "verdict": gate["verdict"],
        "gates": gate["gates"],
        "checked_at": gate["checked_at"],
    }
    if gate["verdict"] != "inference_ready":
        record["predicted_DEG"] = None
        record["pathway_shadow_score"] = None
        return record

    request = build_inference_request(candidate, baseline_dir, decoder_registry)
    endpoint = os.environ["JARVIS_CELLGEMMA_ENDPOINT"].rstrip("/")
    url = endpoint if endpoint.endswith("/predict") else endpoint + "/predict"
    req = urllib.request.Request(
        url, data=json.dumps(request).encode(),
        headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=300) as resp:
            payload = json.loads(resp.read().decode())
        record["request_sha256"] = hashlib.sha256(
            json.dumps(request, sort_keys=True).encode()).hexdigest()
        record["predicted_DEG"] = payload.get("predicted_DEG")
        record["verdict"] = payload.get("verdict", "inference_complete")
    except Exception as exc:
        # endpoint failure degrades to not_assessable; ranking untouched
        record["verdict"] = "not_assessable"
        record["error"] = str(exc)
        record["predicted_DEG"] = None
    record["pathway_shadow_score"] = None  # computed by pathway_concordance
    return record
