"""보정 지표 + 부트스트랩 CI (sepsis-extval 과 동일 로직)."""
import numpy as np
from sklearn.calibration import calibration_curve
from sklearn.metrics import brier_score_loss
from sklearn.linear_model import LogisticRegression


def calibration_metrics(y_true, y_prob, n_bins=5):
    y_true = np.asarray(y_true).astype(float)
    y_prob = np.asarray(y_prob, dtype=float)
    brier = float(brier_score_loss(y_true, y_prob))
    eps = 1e-6
    p = np.clip(y_prob, eps, 1 - eps)
    logit = np.log(p / (1 - p)).reshape(-1, 1)
    lr = LogisticRegression(solver="lbfgs")
    lr.fit(logit, y_true)
    slope = float(lr.coef_[0][0])
    intercept = float(lr.intercept_[0])
    frac_pos, mean_pred = calibration_curve(y_true, y_prob, n_bins=n_bins, strategy="quantile")
    return {"brier": brier, "calibration_slope": slope, "calibration_intercept": intercept,
            "curve": {"mean_pred": mean_pred.tolist(), "frac_pos": frac_pos.tolist()}}


def bootstrap_ci(y_true, y_prob, metric_fn, n_boot=1000, seed=42, alpha=0.05):
    y_true = np.asarray(y_true)
    y_prob = np.asarray(y_prob, dtype=float)
    rng = np.random.default_rng(seed)
    n = len(y_true)
    stats = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        yt = y_true[idx]
        if yt.min() == yt.max():
            continue
        stats.append(metric_fn(yt, y_prob[idx]))
    lo, hi = np.percentile(stats, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return float(lo), float(hi)
