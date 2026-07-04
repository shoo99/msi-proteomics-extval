"""자궁내막 단백체로 MSI-H 분류기 학습(elastic-net LR + HistGBM) + 5-fold CV.
실행: py src/train.py  (repo 루트)
"""
import json
from pathlib import Path

import yaml
import joblib
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score, average_precision_score

from data import align_and_prep
from calibration import calibration_metrics


def main():
    cfg = yaml.safe_load(open("config.yaml", encoding="utf-8"))
    Xtr, ytr, Xex, yex, feats = align_and_prep(
        cfg["data"]["train"], cfg["data"]["external"], cfg["positive"], cfg["max_missing_frac"])
    print("[train endometrial] n=%d MSI-H=%d (%.0f%%) | common proteins=%d"
          % (len(ytr), int(ytr.sum()), 100 * ytr.mean(), len(feats)))
    print("[external colon]   n=%d MSI-H=%d (%.0f%%)" % (len(yex), int(yex.sum()), 100 * yex.mean()))

    models = {
        # 고차원·소표본 → elastic-net(희소·해석가능). HistGBM 비교군.
        "enet_lr": LogisticRegression(penalty="elasticnet", solver="saga",
                                      l1_ratio=0.5, C=0.05, max_iter=8000),
        "histgb": HistGradientBoostingClassifier(random_state=cfg["seed"], max_depth=3,
                                                 learning_rate=0.05),
    }
    cv = StratifiedKFold(5, shuffle=True, random_state=cfg["seed"])
    Path(cfg["models_dir"]).mkdir(exist_ok=True)
    Path(cfg["results_dir"]).mkdir(exist_ok=True)

    internal = {}
    for name, model in models.items():
        oof = cross_val_predict(model, Xtr.values, ytr.values, cv=cv, method="predict_proba")[:, 1]
        internal[name] = {"auroc": float(roc_auc_score(ytr, oof)),
                          "auprc": float(average_precision_score(ytr, oof)),
                          **calibration_metrics(ytr.values, oof)}
        model.fit(Xtr.values, ytr.values)
        joblib.dump({"model": model, "features": feats}, Path(cfg["models_dir"]) / ("%s.joblib" % name))
        m = internal[name]
        print("[endo-CV] %s: AUROC=%.3f AUPRC=%.3f Brier=%.3f"
              % (name, m["auroc"], m["auprc"], m["brier"]))

    json.dump(internal, open(Path(cfg["results_dir"]) / "internal_endometrial.json", "w", encoding="utf-8"),
              indent=2, ensure_ascii=False)
    print("→ 다음: py src/external_validate.py (대장 외부검증)")


if __name__ == "__main__":
    main()
