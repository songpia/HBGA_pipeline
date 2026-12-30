# -*- coding: utf-8 -*-
"""自测闸门断言：读取 tests/entropy_test_out/selftest_summary.csv，逐项判定链路是否真的跑通。
任何一项不过即返回 1。供 CI 与本地手工核查共用：
    python tools/entropy/selftest_assert.py
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.abspath(os.path.join(HERE, "..", "..", "tests", "entropy_test_out", "selftest_summary.csv"))


def main():
    if not os.path.exists(CSV):
        print("找不到自测汇总 %s，请先跑 --selftest" % CSV)
        return 2
    rows = {r["检查项"]: r["结果"] for r in
            csv.DictReader(open(CSV, encoding="utf-8-sig"))}
    checks = [
        ("公开VP7型别数>=2", int(rows["公开参考VP7型别数"]) >= 2),
        ("列级记录>0", int(rows["VP7列级记录数"]) > 0),
        ("列闸门有列通过", int(rows["列闸门通过列数"]) > 0),
        ("0.95聚类拆成>=2簇", int(rows["0.95聚类簇数"]) >= 2),
        ("置换检验p<0.05", float(rows["置换检验p"]) < 0.05),
    ]
    for name, ok in checks:
        print(("PASS " if ok else "FAIL ") + name)
    return 0 if all(ok for _, ok in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
