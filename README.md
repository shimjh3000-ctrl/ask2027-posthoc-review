# JARVIS-Bio-Posthoc

**ASK-2027 공식 이미지 평가 경로에 결합하는 사후 생물학 검증 계층** (JARVIS Sub-System)

공식 순위 고정 → AlphaFold·문헌·CellGemma 근거 부착 → 격리 회귀시험 → 통합 Evidence Card → wet-lab 반증 계획 → 감사 원장 축적.

## 아키텍처 (규정 준수 핵심)

```
[ASK 공식 경로 — 접근 금지]          [사후 검증 경로 — 이 저장소]
Cell Painting 이미지                 frozen candidates_top10.csv
→ channel-robust embedding           → official_rank.py (fingerprint 고정)
→ 후보 10쌍 · 순위 고정 ──일방향──→ → alphafold_lookup.py (CC BY 4.0, 참고자료)
                                     → cellgemma_adapter.py (게이트 통과 시만 추론)
                                     → evidence_card.py (관측/예측/미확인 분리)
                                     → wetlab_plan.py (반증 조건 포함 사전등록)
                                     → ledger.py (append-only 감사 원장)
```

- **순위 불변성**: `official_rank.ranking_fingerprint()`가 SHA-256 지문을 생성하고,
  모든 실행 종료 시 재검증합니다. 외부 모듈 실패·비활성화와 무관하게 순위는 변하지 않습니다 (`tests/test_pipeline.py`).
- **fail-closed CellGemma**: baseline scRNA·decoder·GPU 엔드포인트가 모두 충족될 때만 추론하고,
  아니면 `not_assessable`을 반환합니다. 점수를 날조하지 않습니다.
- **AlphaFold는 참고자료**: pLDDT는 국소 구조 신뢰도일 뿐 약물 결합·인과 표적·약효의 증거가 아닙니다.
  카드에 `not_evidence_of` 명시. Kinome(CC BY-NC)은 `research_only` 격리 필수.
- **shadow score**: CellGemma pathway 정합성은 기록·보고만 하고, 독립 관측 검증 전까지
  공식 순위에 절대 반영하지 않습니다 (`configs/external_model_policy.json`의 승격 게이트 참조).

## 실행

```bash
# 외부 모듈 OFF (오프라인 격리 시험)
PYTHONPATH=src python3 -m jarvis_bio_posthoc.run_pipeline --out results --skip-external

# 외부 모듈 ON (AlphaFold 실시간 조회 + CellGemma 게이트 평가)
PYTHONPATH=src python3 -m jarvis_bio_posthoc.run_pipeline --out results

# 회귀시험 (14 tests: 순위 불변성·격리·게이트·계약·원장)
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

CellGemma 실추론: `JARVIS_CELLGEMMA_ENDPOINT` 환경변수에 추론 서버(Apache-2.0 모델,
약 14.4 GiB 가중치, 약 18 GB VRAM)를 지정하고 `data/baselines/HUVEC_baseline_scRNA.h5ad`
등 실제 baseline 전사체를 배치하면 어댑터가 `cellgemma_inference_request/v1` 계약으로 호출합니다.

## 산출물 (`results/`)

| 산출물 | 설명 |
|---|---|
| `evidence_cards/rankNN_*.json/.md` | 후보별 통합 근거 카드 (영상·문헌·구조·전사 분리 표기) |
| `wetlab_plans/` | 상위 3개 후보 실험계획: 5-arm 설계, 성공·반증 기준, 사전등록 고지 |
| `ledger.sqlite` | append-only 감사 원장 (모듈·버전·해시·판정 전 이력) |
| `pipeline_summary.json` | 실행 요약 및 순위 지문 |
| `af_cache/` | AlphaFold 조회 캐시 (재현성) |

## 7단계 롤아웃 대응 현황

1. 기존 ASK 순위 고정 — **완료** (fingerprint `de7ca60798ec…`)
2. 후보 근거 카드 — **완료** (10쌍, 문헌 등급·신규성 3분류 포함)
3. 외부 모듈 격리 시험 — **완료** (`--skip-external`, 회귀시험 통과)
4. 후보 10쌍 확대 — **완료**
5. 게이트 통과 후보만 CellGemma 추론 — **게이트 구현·통과 0건(정상, baseline 미확보)**
6. 상위 3개 wet-lab 계획·반증 조건 — **완료**
7. 감사 원장 축적 — **완료** (SQLite append-only)

## 라이선스·주의

- AlphaFold DB: CC BY 4.0 (참고자료). AlphaFold Kinome: CC BY-NC 4.0 — 상업 기능 분리 필수.
- CellGemma: Apache 2.0, 연구용. 임상·진단 의사결정 사용 금지.
- 본 계층의 어떤 출력도 ASK 공식 점수·순위를 변경하지 않습니다.
