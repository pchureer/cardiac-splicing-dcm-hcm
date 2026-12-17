#!/usr/bin/env python3
"""
203_patch_f5_titles.py -- Figure 5 only: two titles shortened (one ran past the edge of the figure) and the last
"GAPDH floor" label. Exact text replacement, each fragment must occur exactly once. Words only; no data, no layout.

  cd /data/project/chureeratp/RNA/HEART
  python 203_patch_f5_titles.py            # list only
  python 203_patch_f5_titles.py --apply    # writes; backup <name>.bak203
"""
import os, shutil, sys

PATCHES = [
 ("90_build_f5.py",
  '"B   RBM20\'s targets do not score above the GAPDH control"',
  '"B   RBM20\'s targets do not exceed GAPDH"',
  "Figure 5B title, shorter than the original so it stays inside the figure"),
 ("90_build_f5.py",
  '"C   No candidate scores above the GAPDH control after correction"',
  '"C   No candidate exceeds GAPDH after correction"',
  "Figure 5C title, shorter"),
 ("90_build_f5.py",
  'f"{FLOOR_GENE} floor"',
  'f"{FLOOR_GENE} control"',
  "Figure 5C label: 'GAPDH floor' -> 'GAPDH control'"),
]

def main():
    apply = "--apply" in sys.argv; bad = 0
    for fn, old, new, what in PATCHES:
        if not os.path.exists(fn):
            print(f"MISSING FILE     {fn}"); bad += 1; continue
        src = open(fn, encoding="utf-8").read(); n_old, n_new = src.count(old), src.count(new)
        if n_old == 0 and n_new == 1:
            print(f"ALREADY APPLIED  {fn}: {what}"); continue
        if n_old != 1:
            print(f"NOT CHANGED      {fn}: fragment found {n_old} times (expected 1): {old}"); bad += 1; continue
        if not apply:
            print(f"would change     {fn}: {what}"); continue
        out = src.replace(old, new)
        try:
            compile(src, fn, "exec"); ok_before = True
        except SyntaxError:
            ok_before = False
        if ok_before: compile(out, fn, "exec")          # refuse to write a script that no longer parses
        if not os.path.exists(fn + ".bak203"): shutil.copy2(fn, fn + ".bak203")
        open(fn, "w", encoding="utf-8").write(out); print(f"CHANGED          {fn}: {what}")
    print("\nNothing was written; run again with --apply." if not apply else ("\nDone." if not bad else "\nSome fragments were not changed; paste this output."))

if __name__ == "__main__":
    main()
