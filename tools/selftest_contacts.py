# -*- coding: utf-8 -*-
"""selftest_contacts.py —— contacts 核心逻辑自测（吸收 TRCE-CN_final 的 QA 思路）。

用合成数据 + 已实测的 6K2N/6K2O 接触残基做回归断言，防止偏移 off-by-one 复发：
  * to_canonical / find_best_offset 应判 6K2N 链 B 偏移为 63 而非 64；
  * 接触集必须是位点残果子集、无重复。

纯断言，无外部依赖（MDAnalysis 仅 contact_map 用到，此处不测 IO）。
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import contacts as C

SITE_3 = [81, 167, 169, 170, 171, 172, 174, 184, 185, 209, 212, 216]
SITE_1 = [101, 144, 146, 155, 187, 188, 189, 190, 191]

failures = []


def check(name, cond, detail=""):
    print(("PASS" if cond else "FAIL"), name, detail)
    if not cond:
        failures.append(name)


# 1. to_canonical：VP4 = 局部 + offset
check("to_canonical", C.to_canonical([104, 106], 63) == [167, 169],
      C.to_canonical([104, 106], 63))

# 2. find_best_offset：6K2N 链 B 实测局部接触应判 63（登记 64 为 off-by-one）
pdb_6k2n = [104, 106, 107, 109, 111, 122, 146, 149]
best, hit, total, scores = C.find_best_offset(pdb_6k2n, SITE_3)
check("find_best_offset_6K2N==63", best == 63 and hit == 8 and total == 8,
      f"best={best} hit={hit}/{total}")
check("offset64_worse_6K2N", scores.get(64, 0) < 8, f"offset64 命中 {scores.get(64, 0)}")

# 3. find_best_offset：6K2O 链 A 实测局部接触也应判 63
pdb_6k2o = [104, 109, 111, 121, 122, 146, 149, 153]
best2, hit2, total2, _ = C.find_best_offset(pdb_6k2o, SITE_3)
check("find_best_offset_6K2O==63", best2 == 63 and hit2 == 8, f"best={best2} hit={hit2}/{total2}")

# 4. find_best_offset：site_1 靶标应判 0（VP4 全长编号）
pdb_5cb7 = [101, 187, 188, 189, 190, 191]
best3, hit3, total3, _ = C.find_best_offset(pdb_5cb7, SITE_1)
check("find_best_offset_5CB7==0", best3 == 0 and hit3 == 6, f"best={best3} hit={hit3}/{total3}")

# 5. 接触集子集/重复校验逻辑（越界应被识别）
canon = C.to_canonical(pdb_6k2n, best)
outside = sorted(set(canon) - set(SITE_3))
dup = [x for x in canon if canon.count(x) > 1]
check("contact_subset_no_dup_6K2N", not outside and not dup, f"outside={outside} dup={dup}")

print(f"\n{len(failures)} 项失败" if failures else "\n全部通过")
sys.exit(1 if failures else 0)
