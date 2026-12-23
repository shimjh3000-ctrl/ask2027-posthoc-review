"""Modal GPU job: real CellGemma inference for the 10 frozen ASK candidates.

Run (managed GPU):
    pplx gpu run -- modal run --detach scripts/modal_cellgemma_job.py --n 1   # validation: 1 candidate
    pplx gpu run -- modal run --detach scripts/modal_cellgemma_job.py --n 10 # full run

- Model google/cellgemma-e4b (~14.4 GiB) is downloaded ONCE into volume
  `cellgemma-assets` and reused across runs.
- Baseline: GSE151867 HUVEC static pseudobulk (this repo), top-1000 Source
  ranking + full ctrl expression vector (passed as JSON payload).
- Decoder family: tahoe (10x scRNA drug perturbations) + its mean_delta_global.
- Output: /assets/results/cellgemma_real_run.json on the volume, plus a
  returned JSON summary string (primitives only, allow_pickle=False).
- Post-hoc only: results feed evidence cards; the frozen ranking is untouched.
"""
import json
import re

import modal

app = modal.App("job-cellgemma-inference")

image = (modal.Image.debian_slim(python_version="3.11")
         .pip_install("torch==2.5.1", "transformers==4.48.0", "accelerate==1.2.1",
                      "huggingface_hub", "numpy"))

volume = modal.Volume.from_name("cellgemma-assets", create_if_missing=True)

MODEL_ID = "google/cellgemma-e4b"
DECODER = "tahoe"

SMILES = {
    "Vincristine": "CCC1(CC2CC(C3=C(CCN(C2)C1)C4=CC=CC=C4N3)(C5=C(C=C6C(=C5)C78CCN9C7C(C=CC9)(C(C(C8N6C=O)(C(=O)OC)O)OC(=O)C)CC)OC)C(=O)OC)O",
    "Gemcitabine hydrochloride": "C1=CN(C(=O)N=C1N)C2C(C(C(O2)CO)O)(F)F",
    # PubChem name-registered structure for AMN082 (free base); name/structure
    # ambiguity is recorded in the result metadata.
    "AMN 082 dihydrochloride": "C1=CC=C(C=C1)C(C2=CC=CC=C2)NCCNC(C3=CC=CC=C3)C4=CC=CC=C4",
}

CANDIDATES = [
    {"rank": 1, "compound": "Vincristine", "gene": "COPB2"},
    {"rank": 2, "compound": "Vincristine", "gene": "RPS4X"},
    {"rank": 3, "compound": "Vincristine", "gene": "COPB1"},
    {"rank": 4, "compound": "Vincristine", "gene": "RPS11"},
    {"rank": 5, "compound": "Gemcitabine hydrochloride", "gene": "COPB2"},
    {"rank": 6, "compound": "Vincristine", "gene": "MDM2"},
    {"rank": 7, "compound": "Gemcitabine hydrochloride", "gene": "RPS11"},
    {"rank": 8, "compound": "AMN 082 dihydrochloride", "gene": "MDM2"},
    {"rank": 9, "compound": "AMN 082 dihydrochloride", "gene": "COPB2"},
    {"rank": 10, "compound": "Vincristine", "gene": "COPA"},
]

PAYLOAD_PATH = "scripts/cg_payload.json"  # top1000 + genes + ctrl expr (b64)


@app.function(gpu="L4", timeout=14400, image=image, allow_pickle=False,
              volumes={"/assets": volume})
def run_inference(payload_json: str, n: int, max_new_tokens: int = 8192) -> str:
    import base64

    import numpy as np
    from huggingface_hub import hf_hub_download, snapshot_download
    from transformers import AutoModelForCausalLM, AutoTokenizer

    payload = json.loads(payload_json)
    genes: list[str] = payload["genes"]
    top1000: list[str] = payload["top1000"]
    ctrl = np.frombuffer(base64.b64decode(payload["ctrl_expr_b64"]),
                         dtype=np.float32)
    assert ctrl.shape[0] == len(genes)

    # --- download weights once into the persistent volume ---
    local = snapshot_download(MODEL_ID, cache_dir="/assets/model",
                              allow_patterns=["*.json", "*.safetensors",
                                               "tokenizer*", "decoders/*"])

    mean_delta = json.load(open(hf_hub_download(
        MODEL_ID, f"decoders/{DECODER}/mean_delta_global.json",
        cache_dir="/assets/model")))
    # map gene -> delta, aligned to our gene order
    gidx = {g: i for i, g in enumerate(genes)}
    delta_vec = np.zeros_like(ctrl)
    n_matched = 0
    for g, d in mean_delta.items():
        if g in gidx:
            delta_vec[gidx[g]] = d
            n_matched += 1

    baseline = np.maximum(0.0, ctrl + delta_vec)
    order = np.argsort(-baseline)
    mean_global_top = [genes[i] for i in order[:1000] if baseline[i] > 0]

    tok = AutoTokenizer.from_pretrained(local)
    model = AutoModelForCausalLM.from_pretrained(
        local, torch_dtype="bfloat16").to("cuda")
    model.eval()
    import torch

    results = []
    for cand in CANDIDATES[:n]:
        prompt = (
            f"Drug name: {cand['compound']}\n"
            f"Drug SMILES: {SMILES[cand['compound']]}\n"
            f"Concentration: 10 uM\n"
            f"Source: {', '.join(top1000)}\n"
            f"Mean Global prediction: {', '.join(mean_global_top)}\n"
            f"Target:")
        ids = tok(prompt, return_tensors="pt").to("cuda")
        with torch.no_grad():
            out = model.generate(**ids, max_new_tokens=max_new_tokens,
                                 do_sample=False)
        text = tok.decode(out[0][ids["input_ids"].shape[1]:],
                          skip_special_tokens=True)
        deg, rank = {}, 0
        for m in re.finditer(r"([+-])([A-Z0-9@\-\.]+)", text):
            gene = m.group(2)
            if gene in gidx and gene not in deg:
                rank += 1
                deg[gene] = round(1.0 / rank if m.group(1) == "+" else -1.0 / rank, 4)
        results.append({
            "rank": cand["rank"], "compound": cand["compound"],
            "gene": cand["gene"], "verdict": "inference_complete",
            "n_deg": len(deg), "predicted_DEG": deg,
            "model": MODEL_ID, "decoder": DECODER, "is_stub": False,
            "device": "L4", "max_new_tokens": max_new_tokens,
        })
        print(f"[done] rank {cand['rank']} {cand['compound']} x {cand['gene']}: "
              f"{len(deg)} DEG genes", flush=True)

    output = {
        "schema": "cellgemma_real_run/v1",
        "baseline": "GSE151867 HUVEC static pseudobulk (top-1000 Source)",
        "decoder": DECODER, "mean_delta_genes_matched": n_matched,
        "smiles_note": "AMN 082 uses the PubChem name-registered structure; "
                       "name/structure ambiguity documented.",
        "n_candidates": n, "results": results,
    }
    with open("/assets/results/cellgemma_real_run.json", "w") as fh:
        json.dump(output, fh)
    volume.commit()
    return json.dumps({"verdict": "complete", "n": n,
                       "n_deg": [r["n_deg"] for r in results],
                       "output_path": "/assets/results/cellgemma_real_run.json"})


@app.local_entrypoint()
def main(n: int = 10, max_new_tokens: int = 8192):
    payload = open(PAYLOAD_PATH).read()
    call = run_inference.spawn(payload, n, max_new_tokens)
    print(f"Function call ID: {call.object_id}", flush=True)
