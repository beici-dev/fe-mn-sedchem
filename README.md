# fe-mn-sedchem

## 问题

用 Fe/Mn/Al 之外的主量元素（Ti、Ba、K，成分数据的 clr 变换）能否预测海洋沉积物的 Fe-Mn 双富集？随机交叉验证与空间分块交叉验证差多少？

## 数据来源

sedchem 公开 parquet（PANGAEA 海洋沉积物地球化学汇编，每行带源 DOI）。
富集因子以 Taylor & McLennan（1985）上地壳值归一化到 Al。

## 复现

```bash
conda env create -f environment.yml
conda activate fe-mn-sedchem
make test
make figures
```

## 目录

```
data/raw/          原始数据（只读，不进 Git）
data/processed/    处理后的数据
code/              分析代码
notebooks/         探索性笔记本
results/tables/    结果表
results/figures/   图件（由 make figures 重画）
docs/log.md        工作日志
docs/decisions.md  决定记录
```

## 两条规则

1. 每个数字都能追溯到 `results/`。
2. 每张图都能由 `make figures` 重画。

## 已知局限

已处理的：

- **样品损失**：特征从 Ti/Ba/K 扩到可对照的 Ti/K，并在敏感性表里同时报告两套特征集（每个特征集用自己的完整案例子集）。
- **阈值惯例**：EF 阈值 2/3/5 全部报告，不只 EF>3。
- **“分块 CV 是一族数字”**：区块大小 100/200/500 km 全部报告。
- **标签与特征同源**：特征不含 Fe/Mn/Al，标签由它们定义，不存在直接泄漏；分块 CV 就是区域外推检验。

仍存在的：

- 数据仍是同一份 PANGAEA 汇编，单位修正误差会同时影响特征与标签。
- 分块 AUC 可以低于 0.5：此时“膨胀”只表示跨区块不可迁移，不代表有可用的技能（`ti-k` 特征集就是这种情况）。
- 636 个样品的子集不代表全部 8,704 个样品。
- EF 阈值与上地壳参考值都是惯例选择。
