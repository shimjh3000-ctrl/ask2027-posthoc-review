# CellGemma 실측 추론 서버 — 사양 및 설치 절차 (2026-12-23)

모델: `google/cellgemma-e4b` (Apache 2.0), 체크포인트 약 14.4 GiB, bfloat16.

## 1. 권장 서버 사양

| 항목 | GPU 서버 (권장) | CPU 전용 서버 (가능) |
|---|---|---|
| GPU | 24 GB VRAM 1장 (RTX 4090 / A10G / L4 이상). 공식 권장 약 18 GB VRAM | 없음 |
| RAM | 32 GB 이상 | **64 GB 이상** (가중치 + 활성 메모리) |
| 디스크 | 여유 50 GB (가중치 14.4 GiB + 캐시 + decoder 13종) | 동일 |
| CPU | — | 16코어 이상 권장. **요청당 수십 분~수 시간** 소요 예상 (8,192 토큰 생성) |
| OS | Ubuntu 22.04+, CUDA 12.x | Ubuntu 22.04+ |
| Python | 3.10~3.12 | 동일 |
| 네트워크 | Hugging Face 접근 (1회 다운로드 약 15 GB) | 동일 |

참고: 본 JARVIS 샌드박스(RAM 7 GB, disk 13 GB)는 불가. 최소 16 GB RAM이 절대 하한이나 실용적이지 않음.

## 2. 설치 절차

```bash
# 1) 코드 확보
git clone https://github.com/shimjh3000-ctrl/ask2027-posthoc-review.git
cd JARVIS-Bio-Posthoc

# 2) 환경
python3 -m venv .venv && source .venv/bin/activate
pip install --upgrade pip
pip install torch transformers huggingface_hub anndata accelerate

# 3) 가중치 사전 다운로드 (선택: 기동 시간 단축)
huggingface-cli download google/cellgemma-e4b
# decoders/<name>/mean_delta_global.json, kg_sentences.json 포함

# 4) baseline 파일 배치 (이 저장소에 이미 포함: GSE151867 HUVEC, 1.7 MB)
ls data/baselines/HUVEC_baseline_scRNA.h5ad

# 5) 엔드포인트 기동
python3 scripts/cellgemma_endpoint.py \
    --baseline data/baselines/HUVEC_baseline_scRNA.h5ad \
    --device cuda        # 또는 --device cpu
# 기본 포트 8811. 로그에 "mode: REAL (google/cellgemma-e4b, cuda)" 확인
```

## 3. JARVIS 파이프라인 연결

```bash
export JARVIS_CELLGEMMA_ENDPOINT=http://<서버IP>:8811
export JARVIS_CELLGEMMA_DEVICE=cuda    # 또는 cpu
PYTHONPATH=src python3 -m jarvis_bio_posthoc.run_pipeline --out results
```

검증 포인트:
- 게이트 3개 모두 True → `inference_complete` 10/10
- 카드의 `predicted_DEG`가 채워지고 `pathway_shadow_score` 계산
- 원장 `cellgemma` 엔트리의 `is_stub: false`
- 격리 시험(`--skip-external`)에서 순위 지문 불변

## 4. 운영 주의

- 서버는 사후 검증 경로 전용 — ASK 공식 순위 변경 금지 (엔드포인트는 파이프라인에 읽기 전용으로만 소비됨)
- 1차 검증은 공식 예제 재현부터: 스텁이 아닌 실제 모델로 요청 1건을 보내 응답 형식(`+GENE/-GENE`)이 모델 카드와 일치하는지 먼저 확인할 것
- CPU 모드는 응답 지연이 크므로 어댑터 타임아웃(300초)을 실측 후 상향 필요할 수 있음 (`cellgemma_adapter.py`의 `timeout` 값)
- CellGemma는 연구용: 임상·진단 사용 금지. HUVEC은 미관측 세포주(Unseen Cell Line)이므로 결과는 가설 등급으로만 기록
- decoder는 assay 매칭 필수: 우리 baseline은 10x scRNA → Tahoe 계열 사용 (엔드포인트에 하드코딩됨)

## 5. 차선책 (서버가 당장 없을 때)

- Colab/AI Studio: 공식 노트북(gemma.ai/models/cellgemma/inference)에서 요청당 실행 후, 결과 JSON을 `run_inference` 응답 형식으로 저장해 원장에 수동 적재
- 현재는 L1000 실측 서명(Vincristine·Gemcitabine)으로 전사 근거 슬롯이 이미 채워져 있어 CellGemma 없이도 파이프라인은 완결 상태
