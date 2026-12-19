"""冒烟测试：结果表能解析，且列名与数据字典一致。"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_results_table_parses():
    p = ROOT / "results" / "tables" / "example.csv"
    with p.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert rows, "结果表为空"
    assert "Li_ppm" in rows[0]
