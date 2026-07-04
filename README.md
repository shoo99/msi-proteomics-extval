# msi-proteomics-extval — 조직 초월 MSI 단백체 서명 (자궁내막 → 대장)

> 단백체(mass spec)로 **MSI 상태**를 예측하는 분류기를 CPTAC **자궁내막암**에서 학습하고, **대장암**에서 외부검증(교차조직). "MSI의 단백체 서명이 조직을 넘어 이식되는가?"

## 한 줄 결과
외부(대장) AUROC **0.998**. — 근데 *너무 좋아서* 파헤쳐 보니, 최상위 예측 단백질이 **RPL22L1**(알려진 MSI 마커: RPL22 frameshift→패럴로그 보상 상향). 즉 **누수가 아니라 실재하는 조직 초월 MSI 단백체 서명**. (자세한 해석·한계는 `REPORT.md`)

## 데이터 (무료·공개, 컴파일러 불필요)
CPTAC via **cBioPortal 공개 API**(`src/download.py`, urllib만): 자궁내막 `ucec_cptac_2020`(Dou 2020), 대장 `coad_cptac_2019`(Vasaikar 2019). 질량분석 단백체 + MSI 라벨.

## 빠른 시작
```bash
pip install -r requirements.txt
py src/download.py            # cBioPortal API → data/ (단백체+MSI, 두 코호트)
py src/train.py              # 자궁내막 학습(elastic-net LR + HistGBM) + 5-fold CV
py src/external_validate.py  # 대장 외부검증 + 보정 + 부트스트랩 CI + 생물학 해석
```

## 설계 핵심
- **교차조직 정렬**: 공통 단백질(entrez 교집합, 5,816개) + **코호트별 z-score**(비지도 → 라벨 누수 없음, 플랫폼/조직 정렬).
- 소표본·고차원(n≈81, 5,816 단백질) → **elastic-net**(희소·해석가능) + HistGBM.
- 검증: 자궁내막 내부 CV → **대장 외부검증** + calibration + 부트스트랩 95% CI.
- **정직성 우선**: 결과가 너무 좋으면 의심 → 생물학(RPL22L1)으로 검증.

## 구조
`PROTOCOL.md`(설계) · `REPORT.md`(결과·해석·한계) · `BLOG.md`(스토리) · `src/`(download·data·train·external_validate·calibration) · `results/`(json·calibration.png).

## 라이선스
Apache-2.0. 데이터는 원 출처(CPTAC/cBioPortal) 조건을 따르며 repo에 원자료 미포함(`.gitignore`).
