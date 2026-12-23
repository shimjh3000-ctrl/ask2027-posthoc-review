# JARVIS-Bio Candidate Decision Dashboard

Image ranking FROZEN before this dashboard. Post-hoc evidence only.

| Rank | Candidate | Image (frozen) | Literature | AlphaFold | Target-pathway shadow | Pathway scores | Disposition |
|---:|---|---|---|---|---|---|---|
| 1 | Vincristine × COPB2 | 0.666 | B+ (indirect) | good | ko_mimic_consistent | {'vesicle_transport_COPI': -1.0} | priority |
| 2 | Vincristine × RPS4X | 0.643 | B (indirect) | good | ko_mimic_consistent | {'ribosome_stress_p53': -1.0} | priority |
| 3 | Vincristine × COPB1 | 0.642 | B+ (indirect) | good | ko_mimic_consistent | {'vesicle_transport_COPI': -1.0} | priority |
| 4 | Vincristine × RPS11 | 0.638 | B (indirect) | good | ko_mimic_consistent | {'ribosome_stress_p53': -1.0} | priority |
| 5 | Gemcitabine hydrochloride × COPB2 | 0.636 | C (novel) | good | ko_mimic_consistent | {'vesicle_transport_COPI': -1.0} | novel_priority |
| 6 | Vincristine × MDM2 | 0.632 | B (indirect) | moderate | ko_mimic_consistent | {'ribosome_stress_p53': -1.0} | priority |
| 7 | Gemcitabine hydrochloride × RPS11 | 0.629 | B (indirect) | good | direction_conflict | {'ribosome_stress_p53': 1.0} | additional_verification |
| 8 | AMN 082 dihydrochloride × MDM2 | 0.628 | C+ (novel) | moderate | not_assessable | - | needs_data |
| 9 | AMN 082 dihydrochloride × COPB2 | 0.624 | C (novel) | good | not_assessable | - | needs_data |
| 10 | Vincristine × COPA | 0.623 | B+ (indirect) | good | ko_mimic_consistent | {'vesicle_transport_COPI': -1.0} | priority |

## Legend
- ko_mimic_consistent: drug's MEASURED L1000 signature down-regulates the pathway containing the target gene (consistent with loss-of-function phenocopy)
- direction_conflict: measured signature up-regulates the target pathway — alternative stress response possible
- Dispositions: priority (multi-evidence support), novel_priority (novel + measured support), additional_verification, needs_data (no measured signature)

## Key findings
- Vincristine measured signature down-regulates COPI vesicle transport (supports COPB2/COPB1/COPA phenocopy) and the ribosome-stress/p53 axis (supports RPS4X/RPS11/MDM2) — 7/7 assessable Vincristine candidates consistent
- Gemcitabine down-regulates COPI (supports NOVEL candidate Gemcitabine-COPB2) but up-regulates ribosome-stress/p53 for RPS11 (direction conflict — flag for wet-lab)
- AMN 082 candidates: no measured signature exists (audited data gap)
