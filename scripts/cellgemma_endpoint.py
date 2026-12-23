#!/usr/bin/env python3
"""CellGemma inference endpoint serving the JARVIS-Bio request contract.

Deploy on a machine that can hold the ~14.4 GiB checkpoint
(recommended: >=24 GB RAM for CPU mode / >=18 GB VRAM GPU):
    pip install anndata transformers torch huggingface_hub
    python scripts/cellgemma_endpoint.py --baseline data/baselines/HUVEC_baseline_scRNA.h5ad --device cpu
    # then, from JARVIS-Bio-Posthoc:
    export JARVIS_CELLGEMMA_ENDPOINT=http://<host>:8811
    export JARVIS_CELLGEMMA_DEVICE=cpu
    PYTHONPATH=src python3 -m jarvis_bio_posthoc.run_pipeline --out results

Contract (cellgemma_inference_request/v1, POST /predict):
    {"perturbation_kind": "compound", "perturbation_value": "Vincristine",
     "decoder": "perturbation_smiles", "baseline_state": "HUVEC_baseline_scRNA.h5ad",
     "output": "predicted_residual_DEG (gene, log2fc)"}
Response:
    {"verdict": "inference_complete",
     "predicted_DEG": {"CDK1": -2.1, ...},      # signed residual, top genes
     "model": "google/cellgemma-e4b", "decoder": "tahoe", ...}

--stub mode runs WITHOUT the real weights (deterministic pseudo-output) so the
full JARVIS wiring can be regression-tested on a small machine. Stub responses
are marked is_stub=true and must never be used as biological evidence.
"""
from __future__ import annotations

import argparse
import json
import os
import re
from http.server import BaseHTTPRequestHandler, HTTPServer

import anndata as ad

MODEL_ID = "google/cellgemma-e4b"
DECODER = "tahoe"  # 10x scRNA drug-perturbation family — matches our HUVEC scRNA input
PORT_DEFAULT = 8811


def load_baseline(path: str) -> tuple[list[str], list[str]]:
    """Return (top1000_source_genes, all_genes) from the frozen baseline h5ad."""
    a = ad.read_h5ad(path)
    top = list(a.uns["cellgemma_source_top1000"])
    return top, list(a.var_names)


class CellGemmaRunner:
    """Real runner: builds the model-card prompt and calls the HF checkpoint."""

    def __init__(self, baseline_path: str, device: str, max_new_tokens: int = 4096):
        self.device = device
        self.max_new_tokens = max_new_tokens
        self.top1000, self.genes = load_baseline(baseline_path)
        from transformers import AutoModelForCausalLM, AutoTokenizer  # heavy import
        self.tok = AutoTokenizer.from_pretrained(MODEL_ID)
        self.model = AutoModelForCausalLM.from_pretrained(
            MODEL_ID, torch_dtype="bfloat16").to(device)
        self.model.eval()
        from huggingface_hub import hf_hub_download
        self.mean_delta = json.load(open(hf_hub_download(
            MODEL_ID, f"decoders/{DECODER}/mean_delta_global.json")))
        self.kg_sentences = json.load(open(hf_hub_download(
            MODEL_ID, "kg_sentences.json")))

    def build_prompt(self, req: dict) -> str:
        pert = (f"Drug name: {req['perturbation_value']}\n"
                f"Drug SMILES: {req.get('smiles', 'unknown')}\n"
                f"Concentration: {req.get('concentration', '10 uM')}")
        if req.get("perturbation_kind") == "gene_ko":
            pert = ("Gene knockdown: " + self.kg_sentences.get(
                req["perturbation_value"], req["perturbation_value"]))
        source = ", ".join(self.top1000)
        mean_pred = ", ".join(g for g in self.top1000)  # replace with ranked max(0, ctrl+delta) per model card
        return (f"{pert}\nSource: {source}\n"
                f"Mean Global prediction: {mean_pred}\nTarget:")

    def predict(self, req: dict) -> dict:
        prompt = self.build_prompt(req)
        import torch
        ids = self.tok(prompt, return_tensors="pt").to(self.device)
        with torch.no_grad():
            out = self.model.generate(**ids, max_new_tokens=self.max_new_tokens)
        text = self.tok.decode(out[0][ids["input_ids"].shape[1]:], skip_special_tokens=True)
        # signed residual tokens: +GENE / -GENE, in ranked order
        deg, rank = {}, 0
        for m in re.finditer(r"([+-])([A-Z0-9@\-\.]+)", text):
            gene, sign = m.group(2), 1.0 if m.group(1) == "+" else -1.0
            if gene in self.genes and gene not in deg:
                rank += 1
                deg[gene] = round(sign / rank, 4)  # rank-weighted signed residual placeholder
        return {"verdict": "inference_complete", "predicted_DEG": deg,
                "model": MODEL_ID, "decoder": DECODER,
                "device": self.device, "is_stub": False}


class StubRunner:
    """Deterministic stub for wiring tests. NOT biological evidence."""

    def __init__(self, baseline_path: str):
        self.top1000, self.genes = load_baseline(baseline_path)

    def predict(self, req: dict) -> dict:
        h = hash(json.dumps(req, sort_keys=True)) & 0xFFFFFFFF
        n = 50
        deg = {}
        for i in range(n):
            g = self.genes[(h + i * 7919) % len(self.genes)]
            deg[g] = round((1.0 if ((h >> i) & 1) else -1.0) / (i + 1), 4)
        return {"verdict": "inference_complete", "predicted_DEG": deg,
                "model": "stub", "decoder": "stub",
                "is_stub": True,
                "warning": "stub output for wiring tests only — not biological evidence"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--baseline", default="data/baselines/HUVEC_baseline_scRNA.h5ad")
    ap.add_argument("--device", default=os.environ.get("JARVIS_CELLGEMMA_DEVICE", "cpu"))
    ap.add_argument("--port", type=int, default=PORT_DEFAULT)
    ap.add_argument("--stub", action="store_true")
    args = ap.parse_args()

    runner = StubRunner(args.baseline) if args.stub else \
        CellGemmaRunner(args.baseline, args.device)
    mode = "STUB (wiring test)" if args.stub else f"REAL ({MODEL_ID}, {args.device})"
    print(f"CellGemma endpoint on :{args.port} — mode: {mode}")

    class Handler(BaseHTTPRequestHandler):
        def do_POST(self):
            if self.path != "/predict":
                self.send_error(404)
                return
            length = int(self.headers.get("Content-Length", 0))
            req = json.loads(self.rfile.read(length))
            try:
                resp = runner.predict(req)
                code, body = 200, resp
            except Exception as exc:
                code, body = 500, {"verdict": "not_assessable", "error": str(exc)}
            payload = json.dumps(body).encode()
            self.send_response(code)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)

        def log_message(self, fmt, *a):
            print("[endpoint]", fmt % a)

    HTTPServer(("0.0.0.0", args.port), Handler).serve_forever()


if __name__ == "__main__":
    main()
