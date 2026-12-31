# -*- coding: utf-8 -*-
r"""年份轴核查：入库前置步骤之一。

把「年份字段」与样本号前缀年、文件名日期年、原始相对路径里的年份逐条对账，分三档：
  一致 / 表观冲突-可自动消解 / 需人工核。

口径说明
--------
- 字段年仍是执行口径（按用户决定，不按路径改年）。
- 证据层级：样本号前缀年 ≈ 文件名日期年 > 路径目录名年。前缀年或日期年支持字段年即判一致，
  不再因路径里出现旧年目录名而记冲突。
- 跨年送检：文件名日期年为「字段年+1」且月份在 1—3 月，判可自动消解（采样年为准）。
- 只有在「样本号前缀年与字段年矛盾」「文件名日期年相差 >1 年或在非跨年窗口」「年份缺失」时才进需人工核。

用法
----
  python year_axis_check.py --list 序列清单.xlsx --out year_axis_check.csv [--strict]
  python year_axis_check.py --selftest

--strict 时若存在需人工核记录，退出码 1（供 ingest_precheck 拦截入库）。
--selftest 只用内置合成样例，不读任何私有文件。
"""
import argparse
import re
import sys

RE_Y4 = re.compile(r"(20(?:1[0-9]|2[0-6]))")
RE_DATE = re.compile(r"(20(?:1[0-9]|2[0-6]))(0[1-9]|1[0-2])(0[1-9]|[12]\d|3[01])")
RE_CODE8 = re.compile(r"^(2[0-6])\d{6}$")

COLS = ["序列ID", "年份", "省份", "病毒", "样本编号", "文件名日期年", "样本号前缀年",
        "证据年份集", "v40口径表观冲突", "判定", "依据"]


def years(s):
    return {int(m) for m in RE_Y4.findall(str(s))}


def date_ym(s):
    m = RE_DATE.search(str(s))
    return (int(m.group(1)), int(m.group(2))) if m else (None, None)


def year_code(s):
    s = str(s).strip()
    m = RE_DATE.match(s) or re.match(r"^(20(?:1[0-9]|2[0-6]))\d{3,}$", s)
    if m:
        return int(m.group(1))
    m = RE_CODE8.match(s)
    return 2000 + int(m.group(1)) if m else None


def judge(y, code, fname, path):
    """返回 (判定, 依据, 证据年份集, v40口径是否表观冲突)。"""
    try:
        y = int(y)
    except Exception:
        y = None
    yf, mo = date_ym(fname)
    yc = year_code(code)
    ev = years(fname) | years(path)
    v40 = bool(ev) and (ev != {y})
    if y is None:
        return "需人工核", "年份字段缺失", ev, v40
    if yc == y or yf == y:
        return "一致", "样本号前缀年或文件名日期年支持字段年", ev, v40
    if yf == y + 1 and mo and mo <= 3:
        return "表观冲突-可自动消解", f"跨年送检（文件名日期 {yf}-{mo:02d}），以采样年 {y} 为准", ev, v40
    if yc is not None and yc != y:
        return "需人工核", f"样本号前缀年 {yc} 与字段年 {y} 矛盾", ev, v40
    if yf is not None and yf != y:
        return "需人工核", f"文件名日期年 {yf} 与字段年 {y} 相差 >1 年或在非跨年窗口", ev, v40
    if v40:
        return ("表观冲突-可自动消解",
                f"路径目录名年（{','.join(map(str, sorted(ev)))}）与字段年不符，文件名/样本号无更细证据", ev, v40)
    return "一致", "无冲突", ev, v40


def run_list(path, out, strict=False):
    import pandas as pd
    d = pd.read_excel(path)
    rows = []
    for r in d.to_dict("records"):
        verdict, why, ev, v40 = judge(r.get("年份"), r.get("样本编号"), r.get("文件名"), r.get("原始相对路径"))
        rows.append((r.get("序列ID"), r.get("年份"), r.get("省份"), r.get("病毒"), r.get("样本编号"),
                     date_ym(r.get("文件名"))[0], year_code(r.get("样本编号")),
                     ",".join(map(str, sorted(ev))), v40, verdict, why))
    out_df = pd.DataFrame(rows, columns=COLS)
    out_df.to_csv(out, index=False, encoding="utf-8-sig")
    cnt = out_df["判定"].value_counts().to_dict()
    print(f"[year] 记录 {len(out_df)} 条；一致 {cnt.get('一致', 0)}；"
          f"可自动消解 {cnt.get('表观冲突-可自动消解', 0)}；需人工核 {cnt.get('需人工核', 0)}；报告 {out}")
    need = cnt.get("需人工核", 0)
    if strict and need:
        print(f"[year] --strict：{need} 条需人工核，拦截入库", file=sys.stderr)
        return 1
    return 0


def selftest():
    cases = [
        # (字段年, 样本号, 文件名, 路径, 期望判定)
        (2021, "MON431", "21511002_MON431_TSS20211207-028-01081_C08.ab1",
         r"四川省_2021四川诺如测序\2012年四川诺如测序文件\x.ab1", "一致"),
        (2021, "TSS20220110", "TSS20220110_x.ab1", r"四川省_2021四川", "表观冲突-可自动消解"),
        (2025, "JSWXJN25146", "JSWXJN25146_20200512.ab1", r"江苏省_2025", "需人工核"),
        (2022, "2022007", "2022007_x.ab1", r"吉林省_2022", "一致"),
        (2023, "MON431", "x.ab1", r"山东省_2024", "表观冲突-可自动消解"),
        (None, "x", "x.ab1", r"a_2024", "需人工核"),
    ]
    ok = 0
    for y, code, fname, path, want in cases:
        got, why, _, _ = judge(y, code, fname, path)
        flag = "OK " if got == want else "FAIL"
        if got == want:
            ok += 1
        print(f"{flag} 年{y} 号{code} → {got}（{why}）")
    print(f"[selftest] {ok}/{len(cases)} 通过")
    return 0 if ok == len(cases) else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", help="序列清单.xlsx")
    ap.add_argument("--out", default="year_axis_check.csv")
    ap.add_argument("--strict", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.list:
        ap.error("需要 --list 或 --selftest")
    return run_list(a.list, a.out, a.strict)


if __name__ == "__main__":
    sys.exit(main())
