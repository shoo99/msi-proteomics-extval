# 보고서 — 조직 초월 MSI 단백체 분류 (자궁내막 → 대장)

> TRIPOD+AI 구조. 실제 실행 수치(2026-07-04). ⚠️ **핵심은 near-perfect 결과를 그대로 믿지 않고 생물학으로 검증한 과정.**

## 초록
CPTAC 자궁내막암 단백체로 MSI-H 분류기를 학습(elastic-net)하고 대장암에서 외부검증했다. 외부 AUROC 0.998로 비정상적으로 높아, 아티팩트 여부를 조사한 결과 최상위 예측 단백질이 **RPL22L1**(RPL22 frameshift에 따른 보상적 상향 = 알려진 조직 초월 MSI 마커)임을 확인했다. 즉 near-perfect 성능은 누수가 아니라 **실재하는 조직 초월 MSI 단백체 서명**을 반영한다. 소표본·강한 표현형이라는 한계를 함께 보고한다.

## 방법 (요약)
- 데이터: CPTAC UCEC(학습, n=81, MSI-H 21) / COAD(외부, n=95, MSI-H 22). cBioPortal API.
- 특징: 공통 단백질 5,816개, **코호트별 z-score**(비지도, 누수 없음).
- 모델: elastic-net 로지스틱 + HistGBM. 검증: 5-fold CV → 외부 1회 + 부트스트랩 CI.

## 결과
| 모델 | 데이터 | AUROC | AUPRC | Brier |
|---|---|---|---|---|
| elastic-net | 내부(자궁내막 CV) | 0.983 | 0.951 | 0.123 |
| **elastic-net** | **외부(대장)** | **0.998 (0.992–1.000)** | 0.994 | 0.089 |
| HistGBM | 내부 | 0.974 | 0.928 | 0.051 |
| HistGBM | 외부(대장) | 0.988 (0.969–1.000) | 0.965 | 0.041 |

**⚠️ 적색신호**: 외부(0.998)가 내부(0.983)보다 높고 거의 완벽 → 통상 누수/아티팩트 의심 신호. 그래서 특징을 조사.

## 해석 — 왜 이렇게 높은가 (생물학 검증)
Elastic-net은 **12개 단백질**만 비영으로 선택. 상위:
- **RPL22L1 (+0.549, 지배적)** — RPL22는 poly-A 마이크로새틀라이트를 가져 MSI-H에서 frameshift로 소실 → 패럴로그 **RPL22L1이 보상적으로 상향**. 대장·자궁내막 공통으로 보고된 MSI 마커. → **near-perfect의 핵심 동인이자 생물학적으로 타당**.
- **RAD50 (−0.152), MRE11 (−0.028)** — MRN 복합체(DNA 이중가닥 복구), MSI-H에서 낮음(음수). 복구결핍 표현형과 일치.
- 참고: 고전 마커 **MLH1은 결측 필터로 특징에서 제외**됐고, MSH2/MSH6/EPCAM은 있으나 계수 0 — 즉 모델은 MLH1 없이도 RPL22L1 경로로 MSI를 포착.

→ **결론: near-perfect는 데이터 누수가 아니라, MSI가 조직을 넘어 강하고 해석가능한 단백체 서명(RPL22L1↑, 복구단백질↓)을 갖는다는 실재 현상.** 노벨티 질문("이식되는가?")의 답 = 된다 + 기전도 설명됨.

## 한계 (정직)
- **소표본**(자궁내막 81, 대장 95; MSI-H 각 21/22) → CI는 좁지만 near-perfect 분리는 소표본에서 쉬움.
- **MSI는 강한 표현형** → 상대적으로 "쉬운" 과제. 본 결과는 "임상 MSI 검사를 대체/능가"가 아니라 "**알려진 MSI 마커(RPL22L1)가 조직 초월 단백체 분류를 이끈다**"는 규명.
- 단백체 결측·플랫폼(TMT) 차이, 고전 마커(MLH1) 결측. 다기관·다암종 확장이 후속.

## 재현성
코드·프로토콜 공개(Apache-2.0), cBioPortal 공개 API, 시드 고정. `py src/download.py` → `train.py` → `external_validate.py`.

## 인용
Dou Y, et al. *Proteogenomic Characterization of Endometrial Carcinoma.* Cell 2020. · Vasaikar S, et al. *Proteogenomic Analysis of Human Colon Cancer...* Cell 2019. · 데이터: cBioPortal.
