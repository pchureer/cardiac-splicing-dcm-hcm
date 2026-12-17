#!/usr/bin/env python3
"""
202_patch_figure_wording_rest.py -- the three figure phrases that 201 could not change (they sit inside f-strings or
occur twice). Exact text replacement, each fragment must occur exactly once in its file. Words only; no data, no layout.

  cd /data/project/chureeratp/RNA/HEART
  python 202_patch_figure_wording_rest.py            # list only
  python 202_patch_figure_wording_rest.py --apply    # writes; backup <name>.bak202
"""
import os, shutil, sys

PATCHES = [
 ("39_figure2_discovery.py",
  'f"A   Discovery ({et}):  {ndn:,} down, {nup:,} up"',
  'f"A   {et} in DCM:  {ndn:,} lower, {nup:,} higher"',
  "Figure 2A title: 'SE in DCM: 321 lower, 492 higher' (same length as before)"),
 ("37_figure3_etiology.py",
  '0.10, exon-level, {et} events. "',
  '0.10, distinct {et} events. "',
  "Figure 3 footnote: 'exon-level' -> 'distinct'"),
 ("41_figure6_enrichment.py",
  '"B   Smaller p-values, less meaning"',
  '"B   Whole genome vs tested genes"',
  "Figure 6B title (the docstring on line 9 is left alone)"),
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
        if not os.path.exists(fn + ".bak202"): shutil.copy2(fn, fn + ".bak202")
        open(fn, "w", encoding="utf-8").write(out); print(f"CHANGED          {fn}: {what}")
    print("\nNothing was written; run again with --apply." if not apply else ("\nDone." if not bad else "\nSome fragments were not changed; paste this output."))

if __name__ == "__main__":
    main()
