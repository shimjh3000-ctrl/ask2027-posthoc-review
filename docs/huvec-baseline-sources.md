# CellGemma 추론용 HUVEC baseline scRNA 공개 소스 (조사일: 2026-12-23)

## CellGemma baseline 입력 규격 (모델 카드 기준)

- pseudobulk raw UMI counts → 인간 단백질 코딩 유전자(대문자 HGNC) 서브셋 → library-size normalize → `log1p`
- `Source:` 프롬프트 필드에 발현 > 0 상위 1,000 유전자를 내림차순 랭킹으로 기입
- `Mean Global prediction:` 은 대응 decoder의 `mean_delta_global.json` 사용: `max(0, control + mean_delta_global)`
- **주의**: ExpressionDecoder는 assay가 다르면 전이되지 않음 — HUVEC 10x scRNA 입력에는 10x scRNA 기반 decoder(Tahoe 등)를 써야 하고, 새 assay는 매칭 데이터로 decoder 재학습 필요
- Hugging Face `google/cellgemma-e4b`의 샘플 control cell은 `tahoe`/`k562`만 제공 → HUVEC은 직접 구축 필요

## 후보 데이터셋 (모두 10x Genomics, 처리 UMI count 공개)

| 순위 | Accession | 내용 | 적합성 |
|---|---|---|---|
| 1 | GSE151867 | 정상 배양 HUVEC (Lonza C2519A), 층류 조건 scRNA, processed UMI 제공 | 비처리 baseline으로 가장 적합. ATVBAHA 2021 |
| 2 | GSE135356 | HUVEC scRNA, 삼투 대조군(25 mM mannitol) 포함, 10x HiSeq | 대조군 샘플을 baseline으로 사용 가능. 3샘플 |
| 3 | GSE199071 | 제대 HUCMSC + HUVEC control 통합 scRNA | HUVEC 군집 분리 필요 |
| 4 | GSE98448 | 복제 노화(passages) HUVEC scRNA | 노화 스트레스 상태라 baseline 부적합 가능 — 대조 passage만 사용 |

비추천: 고혈당/TNFα 처리 계열(GSE197955, GSE341403) — 교란 상태라 순수 baseline이 아님.

## 권장 파이프라인

1. GSE151867 (+GSE135356 대조군)의 raw UMI matrix에서 HUVEC 샘플 선택
2. CellGemma 전처리: pseudobulk → 단백질 코딩 HGNC → lib-size norm → log1p → 상위 1,000 유전자
3. decoder는 Tahoe(10x scRNA 약물 교란) 계열 사용, `mean_delta_global.json` 동반
4. `data/baselines/HUVEC_baseline_scRNA.h5ad`로 저장하면 기존 게이트가 자동 통과됨
5. 한계 명시: HUVEC은 CellGemma 학습 교란 데이터셋의 미관측 세포주 — "Unseen Cell Line" 성능(벤치마크 참고)으로 해석하고 결과는 가설 수준으로 기록

## 출처

- CellGemma 모델 카드·추론 가이드: https://gemma.ai/models/cellgemma/model-card/ , https://gemma.ai/models/cellgemma/inference/
- Hugging Face: https://huggingface.co/google/cellgemma-e4b
- GSE151867: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151867
- GSE135356: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE135356
- GSE199071: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA818291
- GSE98448: https://pmc.ncbi.nlm.nih.gov/articles/PMC12138942/
