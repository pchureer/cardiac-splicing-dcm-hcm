#!/usr/bin/env python3
"""
187_b3_b4_facts.py -- two more facts for the manuscript B-list. Reads only.

B3  Does the RBM20 forward null hold under BOTH composition scores?
    Results says: without composition adjustment RBM20 sits above the GAPDH floor in
    7 of 8 model variants; with it, in 0 of 8 (largest margin 0.098). The sentence to
    add is "under either composition score", which is only true if the eight adjusted
    variants span both the nine-marker and the five-marker cardiomyocyte score.
    This prints every RBM20 margin in rbm20_margin_resolve_rl125.tsv with its model
    labels, grouped by whatever column names the composition model, so the claim can
    be read off rather than assumed.

B4  rMATS' own test against the linear model.
    Supplementary Methods says rMATS' likelihood-ratio test gives 93 significant events
    of 172,662 raw rows where the linear model gives 813 of 53,456 exon-level. This
    recomputes the 93 from rmats_magnet_rl125/SE.MATS.JCEC.txt under the same rule
    (FDR < 0.05, |IncLevelDifference| >= 0.10), raw and exon-collapsed, plus FDR-only,
    so the Methods sentence quotes a number regenerated today.

    python 187_b3_b4_facts.py            # from /data/project/chureeratp/RNA/HEART
"""
import os
import sys

import pandas as pd

ROOT = "/data/project/chureeratp/RNA/HEART"
os.chdir(ROOT)
pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 40)
pd.set_option("display.max_rows", 200)

# ----------------------------------------------------------------- B3
print("##### B3  RBM20 forward margins by model variant")
cands = ["rbm20_margin_resolve_rl125.tsv", "rbm20_psi/rbm20_margin_resolve_rl125.tsv",
         "S7_rl125.tsv"]
src = next((c for c in cands if os.path.isfile(c)), None)
if src is None:
    sys.exit("[fail] none of %s found" % cands)
t = pd.read_csv(src, sep="\t")
print(f"file: {src}   rows {len(t)}   columns: {list(t.columns)}")

# columns that label the model: few distinct values, not numeric
label_cols = [c for c in t.columns
              if t[c].nunique(dropna=False) <= 24 and not pd.api.types.is_float_dtype(t[c])]
print("\nlabel-like columns and their values:")
for c in label_cols:
    print(f"  {c:<22} {sorted(map(str, t[c].unique()))}")

# rows about RBM20 (gene column or any cell equal to RBM20)
gene_col = next((c for c in t.columns if c.lower() in ("gene", "candidate", "rbp", "regulator")), None)
if gene_col:
    r = t[t[gene_col].astype(str).str.upper() == "RBM20"]
else:
    r = t[t.apply(lambda row: "RBM20" in map(str, row.values), axis=1)]
print(f"\nRBM20 rows: {len(r)}")
num_cols = [c for c in t.columns if pd.api.types.is_numeric_dtype(t[c])]
show = label_cols + [c for c in num_cols if any(k in c.lower() for k in
                     ("margin", "ci", "lo", "hi", "p", "n_", "floor", "delta", "diff"))]
show = [c for c in dict.fromkeys(show) if c in r.columns]
print(r[show].to_string(index=False))

# composition columns, if any
comp = [c for c in label_cols if any(k in c.lower() for k in ("cell", "comp", "adjust", "model", "cov"))]
if comp:
    print("\ncomposition / model labelling columns:", comp)
    for c in comp:
        print(f"\n  by {c}:")
        g = r.groupby(c, dropna=False)
        for k, sub in g:
            m = [x for x in sub.columns if "margin" in x.lower()]
            if m:
                print(f"    {str(k):<40} n={len(sub):2d}  max margin {sub[m[0]].max():+.3f}  "
                      f"min {sub[m[0]].min():+.3f}")
            else:
                print(f"    {str(k):<40} n={len(sub)}")
print("\nREAD: if the composition-adjusted variants include two different cardiomyocyte scores "
      "(nine-marker and five-marker), and every RBM20 margin under both has its CI crossing the "
      "floor, the sentence 'under either composition score' is supported. If only one score "
      "appears, the sentence must say which one.")

# ----------------------------------------------------------------- B4
print("\n\n##### B4  rMATS native likelihood-ratio test vs the linear model (MAGNet DCM vs NF, SE, 125 bp)")
mats = "rmats_magnet_rl125/SE.MATS.JCEC.txt"
if not os.path.isfile(mats):
    sys.exit(f"[fail] {mats} missing")
m = pd.read_csv(mats, sep="\t", usecols=lambda c: c in
                ("ID", "GeneID", "geneSymbol", "chr", "strand", "exonStart_0base", "exonEnd",
                 "PValue", "FDR", "IncLevelDifference"), low_memory=False)
m["FDR"] = pd.to_numeric(m["FDR"], errors="coerce")
m["d"] = pd.to_numeric(m["IncLevelDifference"], errors="coerce")
raw_n = len(m)
sig_raw = m[(m.FDR < 0.05) & (m.d.abs() >= 0.10)]
fdr_raw = m[m.FDR < 0.05]
print(f"raw rows                                  {raw_n:>8,}")
print(f"  FDR < 0.05 only                         {len(fdr_raw):>8,}")
print(f"  FDR < 0.05 & |dPSI| >= 0.10             {len(sig_raw):>8,}   <- the '93' in Supplementary Methods")
print(f"  direction: {int((sig_raw.d > 0).sum())} up / {int((sig_raw.d < 0).sum())} down")
# exon-level collapse, lowest FDR per exon (same convention as the paper)
m["ekey"] = m["chr"].astype(str) + ":" + m["exonStart_0base"].astype(str) + "-" + m["exonEnd"].astype(str) + ":" + m["strand"].astype(str)
ex = m.sort_values("FDR", kind="mergesort").drop_duplicates("ekey")
sig_ex = ex[(ex.FDR < 0.05) & (ex.d.abs() >= 0.10)]
print(f"exon-level (lowest FDR per exon)          {len(ex):>8,}")
print(f"  FDR < 0.05 & |dPSI| >= 0.10             {len(sig_ex):>8,}")
print(f"  FDR < 0.05 only                         {int((ex.FDR < 0.05).sum()):>8,}")
print(f"ratio linear-model 813 / rMATS raw {len(sig_raw)}  = {813/len(sig_raw):.1f}x" if len(sig_raw) else "")
print("\nNote: rMATS' test takes no covariates; the paper's model adjusts for sex, age and RIN and "
      "applies a coverage mask and a PSI-variance filter before testing, so the two counts are "
      "not estimates of one quantity. The permutations (0 of 54,879 / 54,874) and the direction "
      "replication (1,376/1,800) are the evidence that 813 is not inflated.")

# overlap of the rMATS-significant exons with the paper's 813 (if the sig table is at hand)
sigfile = next((f for f in ("SE_v2filtered_rl125.sig.tsv", "SE_rl125.sig.tsv") if os.path.isfile(f)), None)
if sigfile:
    s = pd.read_csv(sigfile, sep="\t", low_memory=False)
    kcol = next((c for c in s.columns if c.lower() in ("key", "event", "event_id", "ekey")), None)
    if kcol:
        print(f"\n{sigfile}: {len(s)} rows (the paper's significant set); key column {kcol!r}. "
              f"Overlap with the rMATS-native set is not computed here (key formats differ); "
              f"first key of each, for reference: {list(s[kcol][:1])} vs {list(sig_ex['ekey'][:1])}")
print("\n[done]")
