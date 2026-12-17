#!/usr/bin/env python3
"""
207_patch_f1_quiet_style.py -- Figure 1 only: give the last group of panel B its faded style back.

The script draws a group faded when its heading starts with "Prep". Patch 201 renamed that heading to
"Library-preparation check - not replication", so the test no longer matched. This changes the test, nothing else.

  cd /data/project/chureeratp/RNA/HEART
  python 207_patch_f1_quiet_style.py            # list only
  python 207_patch_f1_quiet_style.py --apply    # writes; backup <name>.bak207
"""
import os, shutil, sys

PATCHES = [
 ("43_figure1_design.py",
  'head.startswith("Prep")',
  'head.startswith("Library-preparation")',
  "Figure 1B: the LBNL group is drawn faded again"),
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
        if not os.path.exists(fn + ".bak207"): shutil.copy2(fn, fn + ".bak207")
        open(fn, "w", encoding="utf-8").write(out); print(f"CHANGED          {fn}: {what}")
    print("\nNothing was written; run again with --apply." if not apply else ("\nDone." if not bad else "\nSome fragments were not changed; paste this output."))

if __name__ == "__main__":
    main()
