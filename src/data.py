"""CPTAC 단백체+MSI 로드 · 자궁내막↔대장 공통 단백질 정렬 · 코호트별 z-score.

교차조직 정렬의 핵심:
- 공통 단백질(gene symbol 교집합)만 사용.
- 양 코호트 모두 관측률 충분한 단백질만.
- **코호트별 독립 z-score**(비지도 → 라벨 누수 없음). 서로 다른 플랫폼/배치/조직의
  분포를 정렬해 학습(자궁내막)→검증(대장) 이식을 가능케 함.
"""
import numpy as np
import pandas as pd
from pathlib import Path


def load_cohort(d, positive):
    d = Path(d)
    prot = pd.read_csv(d / "proteomics.csv", index_col=0)      # samples x proteins
    msi = pd.read_csv(d / "msi.csv", index_col=0)["MSI_STATUS"]
    # 이진 라벨: positive=1, MSS=0, 그 외(불명 등) 제거
    y = msi.map(lambda v: 1 if v == positive else (0 if v == "MSS" else np.nan)).dropna().astype(int)
    common = prot.index.intersection(y.index)                 # 단백체+라벨 둘 다 있는 표본
    return prot.loc[common], y.loc[common]


def _zscore(df):
    sd = df.std(ddof=0).replace(0, np.nan)
    return (df - df.mean()) / sd


def align_and_prep(train_dir, ext_dir, positive, max_missing_frac):
    Xtr, ytr = load_cohort(train_dir, positive)
    Xex, yex = load_cohort(ext_dir, positive)

    common = Xtr.columns.intersection(Xex.columns)            # 공통 단백질
    Xtr, Xex = Xtr[common], Xex[common]

    thr = 1 - max_missing_frac                                 # 양 코호트 관측률 필터
    keep = common[(Xtr.notna().mean() >= thr) & (Xex.notna().mean() >= thr)]
    Xtr, Xex = Xtr[keep], Xex[keep]

    # 코호트별 z-score(누수 없음) + 잔여 결측 0(=코호트 평균) 대치
    Xtr = _zscore(Xtr).fillna(0.0)
    Xex = _zscore(Xex).fillna(0.0)
    return Xtr, ytr, Xex, yex, list(keep)
