#!/usr/bin/env python3
"""
201_patch_figure_wording.py -- plain wording inside the six figures, to match the rewritten text (version 4).

Only words inside the pictures change: panel titles, two axis labels, three notes. No number, no data, no layout.
The patch edits the figure-producing scripts, not the PNG files, so the deposited code and the figures stay in step.

  cd /data/project/chureeratp/RNA/HEART
  python 201_patch_figure_wording.py                 # LIST ONLY: shows where each phrase was found; changes nothing
  python 201_patch_figure_wording.py --apply         # writes the changes; each script is first copied to <name>.bak201
  python 201_patch_figure_wording.py --apply --only f5,f3

Each phrase is looked for inside the string literals of the producer scripts (tokenised, so a comment or a variable
name cannot match). A phrase is changed only if it is found the expected number of times; otherwise it is reported and
left alone. Re-running after success prints ALREADY APPLIED. Then regenerate the figures the usual way, e.g.
  python 172_verify_regeneration.py --root . --verify --spec verify_spec.tsv --run
and look at each picture: a longer title must not run into the next panel.
"""
import argparse, glob, io, os, re, shutil, sys, tokenize

# figure key -> (glob patterns of the producer script, [(old phrase, new phrase, expected occurrences)])
PATCHES = {
 "f1": (["43_figure1*.py", "*figure1*.py", "*build_f1*.py"], [
    ("mutual-best-partner rule", "closest-match rule", 1),
    ("Etiology specificity", "Comparisons between diseases", 1),
    ("Platform vs sampling", "Two studies vs one study", 1),
    ("Prep robustness", "Library-preparation check", 1)]),
 "f2": (["*figure2*.py", "*build_f2*.py"], [
    ("Discovery (SE):", "Skipped exons, DCM vs non-failing:", 1)]),
 "f3": (["37_figure3*.py", "*figure3*.py"], [
    ("Etiology contrasts are null", "No difference between diseases", 1),
    ("The null is not low power", "The comparison had power", 1),
    ("Shared program", "Same direction", 1),
    ("significant SE events", "significant skipped exons", 1),
    ("exon-level, SE events", "counted as distinct skipped exons", 1)]),
 "f4": (["38_figure4*.py", "*figure4*.py", "*build_f4*.py"], [
    ("Bounded by measurement", "Limited by technical differences", 1),
    ("against the ceilings", "against the two reference lines", 1)]),
 "f5": (["90_build_f5.py", "*figure5*.py"], [
    ("targets do not clear the floor", "targets do not score above the GAPDH control", 1),
    ("separates from the floor", "scores above the GAPDH control", 1),
    ("margin above the housekeeping floor", "margin over the GAPDH control", None),     # None = one or more
    ("GAPDH floor", "GAPDH control", None)]),
 "f6": (["41_figure6*.py", "*figure6*.py"], [
    ("Background choice, not biology", "The result depends on the reference set", 1),
    ("Smaller p-values, less meaning", "Leading terms with each reference set", 1),
    ("The attractive terms are the artefact", "Genes with two or more event types", 1),
    ("exactly the cardiac story", "the familiar cardiac terms", 1),
    ("nothing survives correction", "no significant term", 1)]),
}

def string_tokens(src):
    """(start_offset, end_offset, text) of every string literal, f-string parts included."""
    lines = src.splitlines(keepends=True); starts = [0]
    for ln in lines: starts.append(starts[-1] + len(ln))
    out = []
    names = {tokenize.STRING}
    for nm in ("FSTRING_MIDDLE",):
        if hasattr(tokenize, nm): names.add(getattr(tokenize, nm))
    for tok in tokenize.generate_tokens(io.StringIO(src).readline):
        if tok.type in names:
            a = starts[tok.start[0] - 1] + tok.start[1]; b = starts[tok.end[0] - 1] + tok.end[1]
            out.append((a, b, src[a:b]))
    return out

def find_script(patterns, root):
    seen = []
    for pat in patterns:
        for f in sorted(glob.glob(os.path.join(root, pat))):
            if f not in seen and not f.endswith(".bak201") and "patch" not in os.path.basename(f): seen.append(f)
    return seen

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--apply", action="store_true"); ap.add_argument("--only", default="")
    ap.add_argument("--root", default="."); a = ap.parse_args()
    only = [k.strip().lower() for k in a.only.split(",") if k.strip()]
    todo = skipped = done = already = 0
    for key, (patterns, items) in PATCHES.items():
        if only and key not in only: continue
        files = find_script(patterns, a.root)
        print(f"\n[{key}] producer script(s): {[os.path.basename(f) for f in files] or 'NOT FOUND - tell Claude the file name'}")
        srcs = {f: open(f, encoding="utf-8").read() for f in files}
        new_srcs = dict(srcs)
        for old, new, expect in items:
            hits = [(f, s0, e0) for f, src in new_srcs.items() for (s0, e0, t) in string_tokens(src) if old in t for _ in range(t.count(old))]
            n_new = sum(t.count(new) for src in srcs.values() for (_, _, t) in string_tokens(src))      # in the files as found on disk
            if not hits and n_new:
                print(f"    ALREADY APPLIED  {new!r}"); already += 1; continue
            if not hits:
                print(f"    NOT FOUND        {old!r}   (the phrase may be split over two strings; paste this line back)"); skipped += 1; continue
            if expect is not None and len(hits) != expect:
                print(f"    AMBIGUOUS        {old!r} found {len(hits)} times, expected {expect}; left alone"); skipped += 1; continue
            print(f"    {'CHANGE' if a.apply else 'would change'}  {old!r}  ->  {new!r}   ({len(hits)}x in {sorted(set(os.path.basename(h[0]) for h in hits))})")
            todo += 1
            if a.apply:
                for f in set(h[0] for h in hits):
                    src = new_srcs[f]; out = []; last = 0
                    for (s0, e0, t) in string_tokens(src):
                        if old in t:
                            out.append(src[last:s0]); out.append(t.replace(old, new)); last = e0
                    out.append(src[last:]); new_srcs[f] = "".join(out)
                done += 1
        if a.apply:
            for f in files:
                if new_srcs[f] != srcs[f]:
                    compile(new_srcs[f], f, "exec")                       # refuse to write a script that no longer parses
                    if not os.path.exists(f + ".bak201"): shutil.copy2(f, f + ".bak201")
                    open(f, "w", encoding="utf-8").write(new_srcs[f]); print(f"    wrote {os.path.basename(f)}  (backup {os.path.basename(f)}.bak201)")
    print(f"\nSUMMARY: {'changed' if a.apply else 'would change'} {done if a.apply else todo}; already applied {already}; not changed {skipped}")
    if not a.apply: print("Nothing was written. Run again with --apply when the list looks right.")
    elif skipped: print("Some phrases were not changed; paste the lines marked NOT FOUND or AMBIGUOUS.")

if __name__ == "__main__":
    main()
