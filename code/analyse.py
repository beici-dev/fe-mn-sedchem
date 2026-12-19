"""Fe-Mn 富集：可预测性与空间验证。

数据：sedchem 公开 parquet（PANGAEA 海洋沉积物）。

问题：用 Fe/Mn/Al 之外的主量元素（成分数据的 clr 变换）能否预测
      Fe-Mn 双富集？随机交叉验证与空间分块交叉验证差多少？

设计：
- 特征不含 Fe/Mn/Al，标签由它们定义，所以不存在直接的标签泄漏；
- 分块 CV 在 100/200/500 km 三个尺度上报告（"空间 CV 是一族数字"）；
- EF 阈值在 2/3/5 上做敏感性（EF>3 只是惯例）；
- 特征集在 ti-ba-k（信号强、样品少）与 ti-k（样品多、信号弱）上对照；
- 分块 AUC 可以低于 0.5：此时"膨胀"只表示跨区块不可迁移，不代表有可利用的技能。

用法：
    python3 code/analyse.py /path/to/sediment_long.parquet
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from beici_core import Measurement, Provenance, Sample, to_csv, unit
from coda import aitchison_distance, clr, variation_matrix
from mapcheck import LogisticRegression, audit, lift, oof_predict, random_folds

ROOT = Path(__file__).resolve().parents[1]
CRUST = {"Al": 8.04, "Fe": 3.50, "Mn": 0.06}  # 上地壳 wt%，Taylor & McLennan 1985
FEATURE_SETS = {"ti-ba-k": ["Ti", "Ba", "K"], "ti-k": ["Ti", "K"]}
MAIN = "ti-ba-k"
BLOCKS = (100.0, 200.0, 500.0)
THRESHOLDS = (2.0, 3.0, 5.0)


def load(parquet: Path) -> pd.DataFrame:
    df = pd.read_parquet(parquet)
    wide = df.pivot_table(index=["doi", "depth_m"], columns="species",
                          values="value", aggfunc="mean").reset_index()
    coords = df.groupby(["doi", "depth_m"])[["lat", "lon"]].first().reset_index()
    return wide.merge(coords, on=["doi", "depth_m"])


def enrich(data: pd.DataFrame) -> pd.DataFrame:
    data = data.copy()
    data["ef_fe"] = (data["Fe"] / data["Al"]) / (CRUST["Fe"] / CRUST["Al"])
    data["ef_mn"] = (data["Mn"] / data["Al"]) / (CRUST["Mn"] / CRUST["Al"])
    return data


def clr_matrix(data: pd.DataFrame, features: list[str]) -> np.ndarray:
    return np.array([clr(row) for row in data[features].to_numpy(float)])


def run_config(data: pd.DataFrame, name: str, features: list[str],
               threshold: float, block_km: float) -> dict | None:
    y = ((data["ef_fe"] > threshold) & (data["ef_mn"] > threshold)).to_numpy(int)
    if y.sum() < 10 or y.sum() == len(y):
        return None
    report = audit(lambda: LogisticRegression(l2=1.0), clr_matrix(data, features), y,
                   data["lat"].to_numpy(float), data["lon"].to_numpy(float),
                   block_km=block_km, seed=0)
    return {
        "feature_set": name, "threshold": threshold, "block_km": block_km,
        "n": len(y), "n_positive": int(y.sum()),
        "auc_random": round(report["random_auc"], 4),
        "auc_blocked": round(report["blocked_auc"], 4),
        "inflation": round(report["inflation"], 4),
        "n_scored": report["n_scored"],
    }


def main(parquet: Path) -> int:
    frame = load(parquet)
    eligible = frame.dropna(subset=["Al", "Fe", "Mn", "lat", "lon"])
    # 每个特征集用自己的完整案例子集，不互相丢弃
    data = enrich(eligible.copy())

    out = ROOT / "results" / "tables"
    out.mkdir(parents=True, exist_ok=True)

    rows = []
    for name, features in FEATURE_SETS.items():
        sub = data.dropna(subset=features)
        for t in THRESHOLDS:
            for b in BLOCKS:
                r = run_config(sub, name, features, t, b)
                if r is not None:
                    rows.append(r)
    with (out / "sensitivity.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    main_feats = FEATURE_SETS[MAIN]
    main_data = data.dropna(subset=main_feats)
    headline = next(r for r in rows if r["feature_set"] == MAIN
                    and r["threshold"] == 3.0 and r["block_km"] == 200.0)
    y = ((main_data["ef_fe"] > 3.0) & (main_data["ef_mn"] > 3.0)).to_numpy(int)
    X = clr_matrix(main_data, main_feats)
    oof = oof_predict(lambda: LogisticRegression(l2=1.0), X, y, random_folds(y, 5, seed=0))
    m = ~np.isnan(oof)
    lf = lift(y[m], oof[m], fractions=(0.1,))

    comp = main_data[main_feats].to_numpy(float)
    varmat = variation_matrix(comp)
    gm_enriched = np.exp(np.log(comp[y == 1]).mean(0)) if (y == 1).any() else comp[0]
    gm_rest = np.exp(np.log(comp[y == 0]).mean(0)) if (y == 0).any() else comp[0]

    summary = {
        "n_eligible_al_fe_mn": len(eligible),
        "n_samples_main": len(main_data),
        "n_positive_ef3": headline["n_positive"],
        "auc_random_ef3_200km": headline["auc_random"],
        "auc_blocked_ef3_200km": headline["auc_blocked"],
        "inflation_ef3_200km": headline["inflation"],
        "lift_top10_ef3": round(lf[0.1]["lift"], 3),
        "capture_top10_ef3": round(lf[0.1]["capture"], 3),
        "aitchison_enriched_vs_rest": round(aitchison_distance(gm_enriched, gm_rest), 4),
        "variation_ti_ba": round(float(varmat[0, 1]), 4),
        "variation_ti_k": round(float(varmat[0, 2]), 4),
        "variation_ba_k": round(float(varmat[1, 2]), 4),
    }

    with (out / "summary.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        for k, v in summary.items():
            w.writerow([k, v])

    main_data[["doi", "depth_m", "lat", "lon", "ef_fe", "ef_mn"]].assign(
        enriched=y).to_csv(out / "samples.csv", index=False)

    prov = Provenance(instrument="sedchem parquet + assay stack",
                      standard="Taylor & McLennan 1985 crust",
                      date="2026-12-20", commit="local")
    measurements = [
        Measurement(sample=Sample(id="fe-mn-sedchem", kind="marine sediment"),
                    analyte=k,
                    quantity=unit("km" if k.endswith("km") else "1").quantity(abs(float(v))),
                    provenance=prov)
        for k, v in summary.items()
    ]
    to_csv(measurements, out / "summary_with_provenance.csv")

    for k, v in summary.items():
        print(f"  {k:<30} {v}")
    print("\n  敏感性（特征集 × 阈值 × 区块）：")
    for r in rows:
        print(f"    {r['feature_set']:<6} EF>{r['threshold']:<3} {r['block_km']:>5.0f} km  "
              f"n={r['n']:>4}  pos={r['n_positive']:>3}  random={r['auc_random']:.3f}  "
              f"blocked={r['auc_blocked']:.3f}  膨胀={r['inflation']:+.3f}")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    raise SystemExit(main(Path(sys.argv[1])))
