"""대장 외부검증(★조직 초월): AUROC/AUPRC + 보정 + 부트스트랩 CI + MMR 단백질 해석.
실행: py src/external_validate.py  (train.py 이후)
"""
import json
from pathlib import Path

import yaml
import joblib
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score, average_precision_score

from data import align_and_prep
from calibration import calibration_metrics, bootstrap_ci


def main():
    cfg = yaml.safe_load(open("config.yaml", encoding="utf-8"))
    Xtr, ytr, Xex, yex, feats = align_and_prep(
        cfg["data"]["train"], cfg["data"]["external"], cfg["positive"], cfg["max_missing_frac"])
    print("[external colon] n=%d MSI-H=%d" % (len(yex), int(yex.sum())))

    rdir = Path(cfg["results_dir"]); rdir.mkdir(exist_ok=True)
    res = {}
    plt.figure(figsize=(5, 5))
    plt.plot([0, 1], [0, 1], "--", color="gray", label="ideal")
    for path in sorted(Path(cfg["models_dir"]).glob("*.joblib")):
        name = path.stem
        b = joblib.load(path)
        Xb = Xex.reindex(columns=b["features"]).fillna(0.0)
        prob = b["model"].predict_proba(Xb.values)[:, 1]
        lo, hi = bootstrap_ci(yex.values, prob, roc_auc_score, seed=42)
        m = {"auroc": float(roc_auc_score(yex, prob)), "auroc_ci95": [lo, hi],
             "auprc": float(average_precision_score(yex, prob)),
             **calibration_metrics(yex.values, prob)}
        res[name] = m
        c = m["curve"]
        plt.plot(c["mean_pred"], c["frac_pos"], marker="o", label=name)
        print("[external colon] %s: AUROC=%.3f [%.3f-%.3f] AUPRC=%.3f Brier=%.3f"
              % (name, m["auroc"], lo, hi, m["auprc"], m["brier"]))

    plt.xlabel("Predicted P(MSI-H)"); plt.ylabel("Observed frequency")
    plt.title("External validation calibration (colon)"); plt.legend()
    plt.savefig(rdir / "calibration.png", dpi=120, bbox_inches="tight")
    json.dump(res, open(rdir / "external_colon.json", "w", encoding="utf-8"), indent=2, ensure_ascii=False)

    # === 생물학 sanity: MSI-H = MMR 결핍 → MMR 단백질 계수 음(낮음) 기대 ===
    try:
        b = joblib.load(Path(cfg["models_dir"]) / "enet_lr.joblib")
        coef = pd.Series(b["model"].coef_[0], index=b["features"])
        nz = int((coef != 0).sum())
        print("=== elastic-net: 비영 특징 %d / %d ===" % (nz, len(coef)))
        mmr = [g for g in cfg["mmr_genes"] if g in coef.index]
        print("=== MMR 단백질 계수(음수=MSI-H에서 낮음 = 생물학적으로 타당) ===")
        print(coef[mmr].to_string() if mmr else "(공통 단백질에 MMR 없음)")
        print("=== |계수| 상위 12 ===")
        top = coef.reindex(coef.abs().sort_values(ascending=False).index).head(12)
        print(top.to_string())
    except Exception as e:
        print("해석 err:", e)
    print("★ 자궁내막→대장 조직 초월 외부검증 완료.")


if __name__ == "__main__":
    main()
