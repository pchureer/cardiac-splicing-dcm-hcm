#!/usr/bin/env bash
#SBATCH -J screen_ext
#SBATCH -p cpu
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH --qos=ngs16
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#
# 198_screen_extension.sbatch
# Extends the genotype identity screen to the 21 runs that were aligned but never screened and that
# belong to cohorts with a control group:
#   Amsterdam PRJNA533243   6 runs (3 control + 3 HCM; its 3 DCM runs are already in the screen)
#   Naples    PRJNA291619   6 runs (4 control + 2 RCM; its 2 DCM runs are already in the screen)
#   GSE89714  PRJNA352990   9 runs (5 HCM septal myectomy + 4 donor control; none screened so far)
# so that every run of these three cohorts has been compared with every sample of the 670-sample
# screen and with each other.
#
# SAME METHOD AS THE SCREEN, nothing re-tuned:
#   - same 3,820-site panel (geno/panel.tsv), same bcftools 1.22 call as 27_genotype_concordance.sbatch
#       bcftools mpileup -f FA -R geno/panel.tsv -b LIST -q 10 -Q 15 -I -a FORMAT/DP --ignore-RG | bcftools call -m
#   - same 28_identity_metrics.py (--mindp 6 --min-shared 200)
#   - same published rule: kinship >= 0.354, IBS0 <= 0.01, mutual best match
#
# NOTHING IN geno/ IS MODIFIED. Everything is written under screen_ext/ (28 hard-codes geno/ paths
# relative to the working directory, so it is run from inside screen_ext/).
#
# THREE GATES decide whether the result may be used (a result of "0 of 0" is a failure, not a pass):
#   A  on the original 670 samples alone, the rule must return exactly the 27 published duplicate
#      pairs (24 LBNL-MAGNet, 2 Colorado, 1 Stanford). This checks my implementation of the rule.
#   B  POSITIVE CONTROL: the 5 Amsterdam/Naples runs already in the screen are genotyped a second time
#      in the new batch under the name <run>__recall. Each must be detected as the duplicate of its
#      own original entry. This shows a duplicate WOULD be found across the old and the new batch.
#   C  every new run must have been compared with at least 600 other samples.
# NNEW in the SUMMARY_ONLY path is taken from the list below, so the list must not be edited between runs.
#
# RUN (a few minutes of mpileup on 26 BAMs plus one pass of 28; 31_rescue was run the same way):
#     cd /data/project/chureeratp/RNA/HEART
#     bash 198_screen_extension.sbatch 2>&1 | tee screen_ext_run.log      # or: sbatch 198_screen_extension.sbatch
#     # to redo only the final summary on existing output:  SUMMARY_ONLY=1 bash 198_screen_extension.sbatch
# Then paste screen_ext/SCREEN_EXT_RESULT.txt
#
# CONFIDENTIALITY: screen_ext/geno/ holds individual genotypes and the per-pair kinship matrix. Like
# geno/, it must never be added to GitHub or Zenodo. SCREEN_EXT_RESULT.txt holds only counts, cohort
# labels, public run accessions and kinship values of flagged pairs.

export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
MINDP="${MINDP:-6}"; MINSHARED="${MINSHARED:-200}"
SUMMARY_ONLY="${SUMMARY_ONLY:-0}"
die() { echo "!! $*"; exit 1; }
cd "$ROOT" || die "cannot cd to $ROOT"
W="$ROOT/screen_ext"; mkdir -p "$W/geno"
rm -f "$W/SCREEN_EXT_OK" "$W/SCREEN_EXT_DUPLICATES_FOUND"

# run | cohort | group   (groups from the ENA metadata; labels follow geno/samples.tsv usage)
NEW="SRR9002793:Amsterdam:ctrl SRR9002794:Amsterdam:ctrl SRR9002795:Amsterdam:ctrl
SRR9002796:Amsterdam:HCM SRR9002797:Amsterdam:HCM SRR9002800:Amsterdam:HCM
SRR2138381:Naples:ctrl SRR2138382:Naples:ctrl SRR2138383:Naples:ctrl SRR2138384:Naples:ctrl
SRR2138385:Naples:RCM SRR2138386:Naples:RCM
SRR5008356:GSE89714:HCM SRR5008357:GSE89714:HCM SRR5008358:GSE89714:HCM SRR5008359:GSE89714:HCM SRR5008360:GSE89714:HCM
SRR5008361:GSE89714:ctrl SRR5008362:GSE89714:ctrl SRR5008363:GSE89714:ctrl SRR5008364:GSE89714:ctrl"
NNEW=$(echo $NEW | wc -w); NREC=5; NALL=$((NNEW + NREC))
RECALL="SRR9002792 SRR9002798 SRR9002799 SRR2138387 SRR2138388"     # already in the screen: positive control

if [ "$SUMMARY_ONLY" != "1" ]; then
  # ---------------------------------------------------------------- 0. preflight
  command -v bcftools >/dev/null || die "bcftools not on PATH"
  BV=$(bcftools --version | head -1)
  echo "$BV"; echo "$BV" | grep -q '^bcftools 1\.22' || die "expected bcftools 1.22 (the screen's version), found: $BV"
  for f in geno/merged.vcf.gz geno/panel.tsv geno/samples.tsv 28_identity_metrics.py; do [ -s "$f" ] || die "missing $f"; done
  [ -s geno/merged.vcf.gz.tbi ] || [ -s geno/merged.vcf.gz.csi ] || die "geno/merged.vcf.gz has no index"
  NS0=$(( $(wc -l < geno/samples.tsv) - 1 )); NP=$(awk 'NF' geno/panel.tsv | wc -l)
  NV0=$(bcftools query -l geno/merged.vcf.gz | wc -l)
  echo "screen as it stands: samples.tsv $NS0   merged.vcf.gz $NV0 samples   panel $NP sites"
  [ "$NS0" -eq 670 ] && [ "$NV0" -eq 670 ] || die "expected 670 samples in geno/samples.tsv and geno/merged.vcf.gz"
  [ "$NP" -eq 3820 ] || die "expected a 3,820-site panel, found $NP"
  # The reference is read from the screen's own VCF header (bcftools mpileup records it there), so the
  # new batch is called against exactly the FASTA the 670 were called against. No script is evaluated.
  HDR=$(bcftools view -h geno/merged.vcf.gz 2>/dev/null)
  if [ -z "${FA:-}" ]; then
    FA=$(printf '%s\n' "$HDR" | grep -m1 '^##reference=' | sed -E 's|^##reference=(file://)?||')
    [ -s "${FA:-/nonexistent}" ] || FA=$(printf '%s\n' "$HDR" | grep -m1 '^##bcftools_mpileupCommand=' | sed -n -E 's/.* -f +([^ ;]+).*/\1/p')
  fi
  [ -s "${FA:-/nonexistent}" ] || die "reference FASTA not found in the header of geno/merged.vcf.gz. Re-run as: FA=/path/to/genome.fa bash 198_screen_extension.sbatch"
  [ -s "$FA.fai" ] || die "$FA has no .fai index"
  echo "reference (from the screen's VCF header): $FA"
  MC=$(printf '%s\n' "$HDR" | grep -m1 '^##bcftools_mpileupCommand=' | sed -E 's/; Date=.*//' | cut -c1-260)
  echo "the screen's recorded mpileup command: ${MC:-<not in header>}"
  if [ -n "$MC" ] && ! printf '%s' "$MC" | grep -q -- '-q 10 -Q 15 -I -a FORMAT/DP --ignore-RG'; then
    die "the screen's recorded mpileup options differ from the ones in this script (-q 10 -Q 15 -I -a FORMAT/DP --ignore-RG). Paste the line above."
  fi

  # ---------------------------------------------------------------- 1. BAM and name lists
  : > "$W/geno/new_bams.txt"; : > "$W/geno/new_names.txt"; : > "$W/geno/new_rows.tsv"
  pick_bam() {  # prints the BAM to genotype from: bqsr if it holds reads, else the raw STAR BAM (as 31 did)
    local id=$1 b
    b=$(ls "$ROOT/$id"/*_starAligned.bqsr.bam 2>/dev/null | head -1)
    if [ -s "$b" ] && [ "$(samtools view "$b" 2>/dev/null | head -1 | wc -l)" -eq 1 ]; then echo "$b"; return; fi
    b=$(ls "$ROOT/$id"/*Aligned.sortedByCoord.out.bam 2>/dev/null | head -1)
    [ -s "$b" ] && { echo "$b"; return; }
    return 1
  }
  for x in $NEW; do
    id=${x%%:*}; rest=${x#*:}; coh=${rest%%:*}; grp=${rest#*:}
    grep -q -P "^${id}\t" geno/samples.tsv && die "$id is already in geno/samples.tsv"
    b=$(pick_bam "$id") || die "no usable BAM for $id"
    pv=$(ls "$ROOT/$id"/*_star.output.panel.vcf.gz 2>/dev/null | head -1)
    echo "$b" >> "$W/geno/new_bams.txt"; echo "$id" >> "$W/geno/new_names.txt"
    printf '%s\t%s\t%s\t%s\t%s\n' "$id" "$coh" "$grp" "$b" "$pv" >> "$W/geno/new_rows.tsv"
    printf '  new     %-11s %-9s %-5s %s%s\n' "$id" "$coh" "$grp" "$(basename "$b")" "$(echo "$b" | grep -q bqsr || echo '   <-- RAW BAM (bqsr empty)')"
  done
  for id in $RECALL; do
    row=$(grep -P "^${id}\t" geno/samples.tsv) || die "$id (positive control) is not in geno/samples.tsv"
    coh=$(echo "$row" | cut -f2); grp=$(echo "$row" | cut -f3)
    b=$(pick_bam "$id") || die "no usable BAM for $id"
    echo "$b" >> "$W/geno/new_bams.txt"; echo "${id}__recall" >> "$W/geno/new_names.txt"
    printf '%s\t%s\t%s\t%s\t%s\n' "${id}__recall" "$coh" "$grp" "$b" "" >> "$W/geno/new_rows.tsv"
    printf '  recall  %-11s %-9s %-5s %s\n' "$id" "$coh" "$grp" "$(basename "$b")"
  done
  [ "$(wc -l < "$W/geno/new_bams.txt")" -eq "$NALL" ] || die "expected $NALL BAMs ($NNEW new + $NREC recall)"

  # ---------------------------------------------------------------- 2. genotype at the panel (27's command)
  echo "genotyping $NALL BAMs at $NP sites ... $(date)"
  rm -f "$W/geno/new.raw.vcf.gz" "$W/geno/new.vcf.gz" "$W/geno/new.vcf.gz.tbi"
  bcftools mpileup -f "$FA" -R geno/panel.tsv -b "$W/geno/new_bams.txt" \
      -q 10 -Q 15 -I -a FORMAT/DP --ignore-RG 2>"$W/geno/new.err" \
    | bcftools call -m -Oz -o "$W/geno/new.raw.vcf.gz" 2>>"$W/geno/new.err"
  [ -s "$W/geno/new.raw.vcf.gz" ] || { tail -5 "$W/geno/new.err"; die "mpileup/call produced nothing"; }
  bcftools reheader -s "$W/geno/new_names.txt" -o "$W/geno/new.vcf.gz" "$W/geno/new.raw.vcf.gz" || die "reheader failed"
  bcftools index -f -t "$W/geno/new.vcf.gz"; rm -f "$W/geno/new.raw.vcf.gz"
  echo "new batch: $(bcftools query -l "$W/geno/new.vcf.gz" | wc -l) samples, $(bcftools view -H "$W/geno/new.vcf.gz" | wc -l) sites   $(date)"

  # ---------------------------------------------------------------- 3. merge with the existing 670 (read-only)
  rm -f "$W/geno/merged.vcf.gz" "$W/geno/merged.vcf.gz.tbi" "$W/geno/gt.txt" "$W/geno/gt.samples"
  bcftools merge -m none -Oz -o "$W/geno/merged.vcf.gz" geno/merged.vcf.gz "$W/geno/new.vcf.gz" 2>"$W/geno/merge.err" \
    || { tail -5 "$W/geno/merge.err"; die "merge failed"; }
  bcftools index -f -t "$W/geno/merged.vcf.gz"
  NV=$(bcftools query -l "$W/geno/merged.vcf.gz" | wc -l)
  echo "merged: $NV samples, $(bcftools view -H "$W/geno/merged.vcf.gz" | wc -l) sites"
  [ "$NV" -eq $((670 + NALL)) ] || die "expected $((670 + NALL)) samples after the merge (670 + $NNEW + $NREC), found $NV"
  cmp -s <(bcftools query -l geno/merged.vcf.gz) <(bcftools query -l "$W/geno/merged.vcf.gz" | head -670) \
    || die "the first 670 samples of the merged file are not the original 670, in order"
  { cat geno/samples.tsv; cat "$W/geno/new_rows.tsv"; } > "$W/geno/samples.tsv"

  # ---------------------------------------------------------------- 4. the screen's own metric script
  echo "running 28_identity_metrics.py on $((670 + NALL)) samples ... $(date)"
  ( cd "$W" && python3 "$ROOT/28_identity_metrics.py" --mindp "$MINDP" --min-shared "$MINSHARED" ) > "$W/28_report.txt" 2>&1 \
    || { tail -15 "$W/28_report.txt"; die "28_identity_metrics.py failed"; }
  echo "28 finished $(date); its own report is in screen_ext/28_report.txt"
fi

# ------------------------------------------------------------------ 5. the published rule, with gates
[ -s "$W/geno/identity_metrics.tsv" ] || die "screen_ext/geno/identity_metrics.tsv not found"
W="$W" NNEW="$NNEW" python3 - <<'PY' | tee "$W/SCREEN_EXT_RESULT.txt"
import os, sys, re
import pandas as pd

W = os.environ["W"]
NNEW = int(os.environ["NNEW"])
KIN, IBS = 0.354, 0.01
t = pd.read_csv(os.path.join(W, "geno", "identity_metrics.tsv"), sep="\t")
meta = pd.read_csv(os.path.join(W, "geno", "samples.tsv"), sep="\t").set_index("sample")
ids = set(meta.index)
print("SCREEN EXTENSION - Amsterdam, Naples and GSE89714")
print("columns of identity_metrics.tsv:", ", ".join(t.columns))

def fail(msg):
    print("\n*** " + msg)
    print("*** NOT USABLE. Paste this file; do not proceed to phase 2.")
    sys.exit(0)

# ---- locate columns without assuming their names
head = t.head(2000)
scols = [c for c in t.columns if head[c].astype(str).isin(ids).mean() > 0.9][:2]
kcol = next((c for c in t.columns if re.search(r"kin", c, re.I)), None)
icol = next((c for c in t.columns if re.search(r"ibs0", c, re.I)), None)
ncol = next((c for c in t.columns if re.search(r"shared|n_?sites|^n$", c, re.I)), None)
if len(scols) != 2 or kcol is None or icol is None:
    fail(f"could not identify the sample / kinship / IBS0 columns (samples={scols}, kinship={kcol}, ibs0={icol})")
a, b = scols
t = t.rename(columns={a: "a", b: "b", kcol: "kin", icol: "ibs0"})
t["a"] = t["a"].astype(str); t["b"] = t["b"].astype(str)
if t["ibs0"].max() > 1.0:                       # stored as a count, not a proportion
    if ncol is None:
        fail("IBS0 looks like a count and no shared-site column was found to convert it")
    t["ibs0"] = t["ibs0"] / t[ncol]
t = t[t["kin"].notna()]
print(f"using: samples=({a},{b}) kinship={kcol} ibs0={icol}" + (f" n={ncol}" if ncol else ""))
print(f"comparable pairs in the table: {len(t):,}")

is_recall = lambda s: s.endswith("__recall")
orig = set(pd.read_csv(os.path.join(os.path.dirname(W), "geno", "samples.tsv"), sep="\t")["sample"].astype(str))
new = [s for s in meta.index if s not in orig and not is_recall(s)]
rec = [s for s in meta.index if is_recall(s)]
coh = meta["cohort"].to_dict()

def rule(pairs):
    """published rule on a set of pairs: kinship >= 0.354, IBS0 <= 0.01, mutual best match (by kinship)"""
    long = pd.concat([pairs[["a", "b", "kin"]], pairs.rename(columns={"a": "b", "b": "a"})[["a", "b", "kin"]]],
                     ignore_index=True)
    best = long.loc[long.groupby("a")["kin"].idxmax()].set_index("a")["b"].to_dict()
    hit = pairs[(pairs.kin >= KIN) & (pairs.ibs0 <= IBS)]
    return hit[[best.get(x) == y and best.get(y) == x for x, y in zip(hit.a, hit.b)]]

ok = True
# ---- GATE A: the original 670 alone must give the 27 published pairs
pa = t[t.a.isin(orig) & t.b.isin(orig)]
da = rule(pa)
comp = da.apply(lambda r: " - ".join(sorted([coh[r.a], coh[r.b]])), axis=1).value_counts().to_dict() if len(da) else {}
want = {"LBNL - MAGNet": 24, "Colorado - Colorado": 2, "Stanford - Stanford": 1}
ga = (len(da) == 27 and comp == want)
print(f"\nGATE A  original 670 samples: {len(pa):,} pairs (published: 222,870); duplicate pairs under the rule: {len(da)}  {comp}")
print("        " + ("PASS - the 27 published pairs are reproduced" if ga else f"FAIL - expected 27 = {want}"))
ok &= ga

# ---- GATE B: positive control, each recalled run must pair with its own original
print("\nGATE B  positive control (runs genotyped a second time in the new batch)")
pb = rule(t)                                     # all 687, recalls included
gb = len(rec) == 5
for r in sorted(rec):
    o = r[:-len("__recall")]
    row = t[((t.a == r) & (t.b == o)) | ((t.a == o) & (t.b == r))]
    found = ((pb.a == r) & (pb.b == o)).any() or ((pb.a == o) & (pb.b == r)).any()
    k = f"kinship {row.kin.iloc[0]:.3f}, IBS0 {row.ibs0.iloc[0]:.4f}" if len(row) else "pair not comparable"
    print(f"        {o:<11} vs its recall: {k}   {'detected' if found else 'NOT DETECTED'}")
    gb &= bool(found)
print("        " + ("PASS - 5 of 5 planted duplicates detected" if gb else "FAIL - a known duplicate was missed (or fewer than 5 recalls present)"))
ok &= gb

# ---- GATE C: every new run compared widely
print("\nGATE C  comparisons per new run (other samples compared, recalls excluded)")
tt = t[~t.a.map(is_recall) & ~t.b.map(is_recall)]            # the 670 + new runs
gc = len(new) == NNEW
for s in sorted(new):
    p = tt[(tt.a == s) | (tt.b == s)]
    if len(p):
        j = p.kin.idxmax(); other = p.loc[j, "b"] if p.loc[j, "a"] == s else p.loc[j, "a"]
        print(f"        {s:<11} {coh[s]:<9} {meta.loc[s,'group']:<5} compared with {len(p):>3}   max kinship {p.kin.max():.3f} (partner cohort: {coh[other]})")
    else:
        print(f"        {s:<11} compared with   0")
    gc &= len(p) >= 600
print("        " + ("PASS" if gc else f"FAIL - a new run has fewer than 600 comparisons (or fewer than {NNEW} new runs present)"))
ok &= gc

# ---- the census on the 682
d = rule(tt)
key = lambda r: tuple(sorted([r.a, r.b]))
known = set(da.apply(key, axis=1)) if len(da) else set()
newdup = d[[key(r) not in known for r in d.itertuples()]] if len(d) else d
lost = known - (set(d.apply(key, axis=1)) if len(d) else set())
print(f"\nRESULT  {670 + NNEW} samples (670 + {NNEW}): {len(tt):,} comparable pairs; duplicate pairs under the rule: {len(d)}")
print(f"        of the 27 published pairs, still detected: {27 - len(lost)}")
print(f"        NEW duplicate pairs (involving a newly screened run or changed by it): {len(newdup)}")
for r in newdup.itertuples():
    print(f"          {r.a} ({coh[r.a]}, {meta.loc[r.a,'group']})  ==  {r.b} ({coh[r.b]}, {meta.loc[r.b,'group']})   kinship {r.kin:.3f}  IBS0 {r.ibs0:.4f}")
near = tt[(tt.a.isin(new) | tt.b.isin(new)) & (tt.kin >= 0.30)]
near = near[[key(r) not in set(newdup.apply(key, axis=1)) for r in near.itertuples()]] if len(newdup) else near
print(f"        pairs involving a new run with kinship >= 0.30 that are NOT called duplicates: {len(near)}")
for r in near.sort_values("kin", ascending=False).head(10).itertuples():
    print(f"          {r.a} ({coh[r.a]})  ~  {r.b} ({coh[r.b]})   kinship {r.kin:.3f}  IBS0 {r.ibs0:.4f}")

print()
if not ok:
    print("VERDICT: a gate FAILED. The extension is not usable as it stands. Paste this file.")
elif len(newdup) or lost:
    open(os.path.join(W, "SCREEN_EXT_DUPLICATES_FOUND"), "w").write("see SCREEN_EXT_RESULT.txt\n")
    print("VERDICT: gates passed and the census CHANGED (new or lost duplicate pairs above).")
    print("         Phase 2 stays blocked until the exclusions are decided. Paste this file.")
else:
    open(os.path.join(W, "SCREEN_EXT_OK"), "w").write(f"gates A, B, C passed; no duplicate involves the {NNEW} newly screened runs\n")
    print(f"VERDICT: gates passed; none of the {NNEW} newly screened runs is a duplicate of any other sample.")
    print("         Every Amsterdam, Naples and GSE89714 run is independent of the 670 and of each other.")
    print("         screen_ext/SCREEN_EXT_OK written - phase 2 (199) may run.")
PY
echo "result: $W/SCREEN_EXT_RESULT.txt"
