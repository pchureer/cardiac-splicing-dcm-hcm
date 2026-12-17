#!/usr/bin/env python3
"""
204_compare_lvef_regenerated.py -- how different are the three regenerated LVEF tables from the submitted ones?

READ-ONLY. Compares each submitted file in a verify_backup directory with its *.regenerated copy, field by field:
text fields must be identical; numbers are compared by relative difference. It also counts values that sit on
different sides of 0.05 in any column whose name starts with FDR or p_.

  cd /data/project/chureeratp/RNA/HEART
  python 204_compare_lvef_regenerated.py --backup verify_backup_20261215_100226
"""
import argparse, os, sys

FILES = ["S3_lvef_rl125.tsv", "SupplementaryTable10_lvef_summary_rl125.tsv", "SupplementaryData_lvef_all_events_rl125.tsv"]

def num(s):
    try:
        return float(s)
    except ValueError:
        return None

def compare(a_path, b_path):
    A = open(a_path, encoding="utf-8").read().split("\n"); B = open(b_path, encoding="utf-8").read().split("\n")
    out = dict(lines=(len(A), len(B)), text_diff=0, field_count_diff=0, numeric=0, differing=0, over_1e9=0, over_1e6=0,
               max_rel=0.0, max_where="", crossing=0, first_col_diff=0)
    header = None
    for i, (la, lb) in enumerate(zip(A, B), 1):
        fa, fb = la.split("\t"), lb.split("\t")
        if len(fa) != len(fb):
            out["field_count_diff"] += 1; continue
        if all(num(x) is None for x in fa if x != ""):
            header = fa                                   # a line with no number: the column names from here on
        if fa and fb and fa[0] != fb[0]: out["first_col_diff"] += 1
        for j, (x, y) in enumerate(zip(fa, fb)):
            nx, ny = num(x), num(y)
            if nx is None or ny is None:
                if x != y: out["text_diff"] += 1
                continue
            out["numeric"] += 1
            if nx == ny: continue
            if nx != nx and ny != ny: continue            # both NaN
            out["differing"] += 1
            rel = abs(nx - ny) / max(abs(nx), abs(ny), 1e-300)
            if rel > 1e-9: out["over_1e9"] += 1
            if rel > 1e-6: out["over_1e6"] += 1
            col = header[j] if header and j < len(header) else f"col{j+1}"
            if rel > out["max_rel"]: out["max_rel"] = rel; out["max_where"] = f"line {i}, column {col}: {x} vs {y}"
            if (col.startswith("FDR") or col.startswith("p_")) and ((nx < 0.05) != (ny < 0.05)): out["crossing"] += 1
    return out

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--backup", required=True); a = ap.parse_args()
    ok_all = True
    for f in FILES:
        s, r = os.path.join(a.backup, f), os.path.join(a.backup, f + ".regenerated")
        if not (os.path.exists(s) and os.path.exists(r)):
            print(f"{f}: submitted or regenerated copy not found in {a.backup}"); ok_all = False; continue
        o = compare(s, r)
        same_shape = o["lines"][0] == o["lines"][1] and o["field_count_diff"] == 0
        noise = same_shape and o["text_diff"] == 0 and o["first_col_diff"] == 0 and o["over_1e9"] == 0 and o["crossing"] == 0
        ok_all &= noise
        print(f"\n{f}")
        print(f"  lines submitted / regenerated: {o['lines'][0]:,} / {o['lines'][1]:,}   lines with a different number of fields: {o['field_count_diff']}")
        print(f"  text fields that differ: {o['text_diff']}   rows whose first field (event) differs: {o['first_col_diff']}")
        print(f"  numbers compared: {o['numeric']:,}   not bit-identical: {o['differing']:,}   relative difference > 1e-9: {o['over_1e9']:,}   > 1e-6: {o['over_1e6']:,}")
        print(f"  largest relative difference: {o['max_rel']:.3g}   ({o['max_where']})")
        print(f"  FDR or p values on different sides of 0.05: {o['crossing']}")
        print("  VERDICT:", "floating-point noise only (same rows, same text, no number differs beyond 1e-9)" if noise else "*** MORE THAN NOISE - paste this output")
    print("\nOVERALL:", "all three files differ only by floating-point noise." if ok_all else "*** at least one file differs by more than noise.")

if __name__ == "__main__":
    main()
