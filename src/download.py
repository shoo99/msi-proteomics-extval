"""cBioPortal 공개 API → CPTAC MSI 라벨 + 질량분석 단백체 매트릭스 다운로드.
자궁내막(ucec_cptac_2020, 학습) · 대장(coad_cptac_2019, 외부검증). data/ 에 CSV 저장.
컴파일러·패키지(cptac) 불필요 — 표준 urllib 만 사용.
실행: py src/download.py   (repo 루트에서)
"""
import json
import urllib.request
from pathlib import Path

import pandas as pd

BASE = "https://www.cbioportal.org/api"
UA = {"User-Agent": "Mozilla/5.0"}

STUDIES = {"endometrial": "ucec_cptac_2020", "colon": "coad_cptac_2019"}


def _get(path):
    req = urllib.request.Request(BASE + path, headers=UA)
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.loads(r.read().decode("utf-8"))


def _post(path, body):
    req = urllib.request.Request(BASE + path, data=json.dumps(body).encode("utf-8"),
                                 headers={**UA, "Content-Type": "application/json"}, method="POST")
    with urllib.request.urlopen(req, timeout=600) as r:
        return json.loads(r.read().decode("utf-8"))


def fetch_cohort(name, study, outroot="data"):
    outdir = Path(outroot) / name
    outdir.mkdir(parents=True, exist_ok=True)

    # 1) MSI 라벨 (sample-level clinical)
    cd = _get("/studies/%s/clinical-data?clinicalDataType=SAMPLE&projection=DETAILED" % study)
    msi = {x["sampleId"]: x["value"] for x in cd if x.get("clinicalAttributeId") == "MSI_STATUS"}
    pd.Series(msi, name="MSI_STATUS").rename_axis("sampleId").to_frame().to_csv(outdir / "msi.csv")

    # 2) 단백체 매트릭스 (long → wide, hugoGeneSymbol 기준으로 조직 간 정렬 가능)
    prof = "%s_protein_quantification" % study
    data = _post("/molecular-profiles/%s/molecular-data/fetch?projection=DETAILED" % prof,
                 {"sampleListId": "%s_all" % study})
    df = pd.DataFrame(
        [(x["sampleId"], x.get("hugoGeneSymbol") or str(x.get("entrezGeneId")), x["value"]) for x in data],
        columns=["sampleId", "gene", "value"])
    wide = df.pivot_table(index="sampleId", columns="gene", values="value", aggfunc="mean")
    wide.to_csv(outdir / "proteomics.csv")
    print("[%s/%s] samples=%d proteins=%d MSI_labeled=%d (MSI-H=%d)"
          % (name, study, wide.shape[0], wide.shape[1], len(msi),
             sum(v == "MSI-H" for v in msi.values())), flush=True)


if __name__ == "__main__":
    for name, study in STUDIES.items():
        fetch_cohort(name, study)
    print("DONE", flush=True)
