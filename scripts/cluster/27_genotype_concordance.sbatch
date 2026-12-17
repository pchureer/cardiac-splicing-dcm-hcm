#!/bin/bash
#SBATCH -p cpu
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH --qos=ngs16
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#
# GENOTYPE CONCORDANCE ACROSS BIOPROJECTS -- the last Phase 0 item.
#
# THE QUESTION
# ------------
# The paper claims replication across five INDEPENDENT cohorts. If one individual were
# banked in two bioprojects, that cohort is not independent and the claim is damaged.
# Metadata cannot settle it -- accessions are assigned per submission and would not
# reveal a re-banked heart. Genotypes can.
#
# WHY THIS GENOTYPES FROM BAMs RATHER THAN THE EXISTING VCFs
# ----------------------------------------------------------
# The per-sample VCFs are GATK output and therefore emit VARIANT SITES ONLY. A site
# absent from a sample's VCF is ambiguous: hom-ref, or no coverage. Neither way of
# resolving that works:
#   * treat missing as hom-ref -> unrelated people look nearly identical, because
#     almost every panel site is hom-ref in almost everyone. Tested on simulated data:
#     the duplicate pair lands at 0.826 while unrelated pairs reach 0.740. No usable gap.
#   * treat missing as uncalled -> two samples are only ever compared where BOTH are
#     variant, so concordance is inflated toward 1 for every pair.
# Calling genotypes from the BAMs at a fixed site list removes the ambiguity: hom-ref is
# a call, and no coverage is genuinely missing. On simulated data that restores the
# separation to duplicate 0.977 against unrelated max 0.496 -- a gap of 0.48, with the
# 0.85 threshold sitting ~19 SD above the unrelated maximum.
#
# STEPS
#   1) site panel from the small per-sample *_star.output.panel.vcf.gz files: autosomal
#      biallelic SNVs that are variant in 10-60% of a sampled subset, i.e. common
#      polymorphisms in THIS sample set. Deriving it from the data matters because
#      RNA-seq only covers expressed regions, and which regions are expressed differs
#      between cohorts.
#   2) bcftools mpileup + call at exactly those sites, on the bqsr BAMs, in chunks of
#      CHUNK samples run in parallel, then merge.
#   3) all-pairs concordance in numpy over sites called in both members of a pair.
#   4) the distribution, a data-driven threshold, and every CROSS-BIOPROJECT pair.
#
# NEVER touches the *_starAligned.g.vcf files -- those are 0.7-2 GB each.
#
# RUN THE TRIAL FIRST (about 20 minutes, confirms discovery and the panel):
#     cd /data/project/chureeratp/RNA/HEART
#     SUBSET=40 sbatch 27_genotype_concordance.sbatch
#
# THE FULL RUN. Wipe geno/ first -- the panel and the sample list both change.
#     rm -rf geno
#     sbatch 27_genotype_concordance.sbatch                       # with an allocation
#
# NO QUOTA / SHARED NODE. Run it in bursts: start once without RESUME, then restart
# with RESUME=1 as often as you like. Finished chunks are skipped, so each restart
# only genotypes what is still missing and nothing is ever redone.
#     setsid nohup env JOBS=2 nice -n 19 bash 27_genotype_concordance.sbatch \
#           > geno_full.log 2>&1 &
#     # ... later, after a stop, a kill, or a lost node:
#     setsid nohup env RESUME=1 JOBS=2 nice -n 19 bash 27_genotype_concordance.sbatch \
#           > geno_resume.log 2>&1 &
# RESUME=1 reuses geno/samples.tsv and geno/panel.tsv byte-for-byte; it refuses to run
# if either is missing, because chunks called at a different panel cannot be merged.
#
# WHAT CHANGED AFTER THE 33-SAMPLE TRIAL
#   * the trial's site panel was 2,530 sites against an NSITES cap of 5,000, so the cap
#     was never binding. The 10-60% frequency band was. BAND_LO/BAND_HI now default to
#     0.05-0.80, which widens the panel without making mpileup any slower per site.
#   * the trial's unrelated maximum was 0.829 against a 0.85 line -- uncomfortably close.
#     Raw concordance cannot fix that: its spread (sd 0.069 on 332 shared sites) is mostly
#     shared ancestry, not sampling noise, so more sites barely narrow it. Step 5 now
#     calls 28_identity_metrics.py, which uses KING-robust kinship and IBS0 instead. Both
#     are constructed to cancel population structure, and duplicates sit at kinship ~0.5
#     against ~0 for everyone else -- a gap that does not shrink as the cohort grows.
date
export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ROOT=/data/project/chureeratp/RNA/HEART
cd "$ROOT"
mkdir -p geno
NSITES=${NSITES:-5000}    # CAP on panel size. In the 33-sample trial this was NOT the
                          # binding constraint -- the band below produced 2,530 sites out
                          # of a cap of 5,000. Raising NSITES alone will do nothing.
BAND_LO=${BAND_LO:-0.05}  # a site must be variant in >= this fraction of panel VCFs
BAND_HI=${BAND_HI:-0.80}  # ... and <= this fraction. THIS is what sets the site count.
                          # The trial ran 0.10-0.60 and got 2,530 sites; 0.05-0.80 should
                          # roughly double that at no extra genotyping cost per site.
NPANEL=${NPANEL:-60}      # panel VCFs sampled to choose sites
SUBSET=${SUBSET:-0}       # >0 = this many samples, balanced across cohorts (trial)
CHUNK=${CHUNK:-80}        # BAMs per mpileup process
JOBS=${JOBS:-8}           # parallel mpileup processes
MINDP=${MINDP:-6}         # minimum depth for a genotype to count
MINSHARED=${MINSHARED:-200}  # minimum sites shared by a pair to compare it
RESUME=${RESUME:-0}       # 1 = keep the existing sample list, site panel and any chunk
                          # VCFs already produced, and genotype only what is missing.
                          # Use it to run the job in short bursts on a shared node:
                          # stop it whenever the node gets busy, restart with RESUME=1
                          # and nothing already done is repeated.

nlines () { awk 'NF' "$1" 2>/dev/null | wc -l; }   # always one number, never fails
command -v bcftools >/dev/null || { echo "bcftools not on PATH"; exit 1; }
echo "bcftools: $(bcftools --version | head -1)"

FA=$(ls /data/project/chureeratp/hg38/ref/*.fa /data/project/chureeratp/hg38/ref/*.fasta \
     2>/dev/null | head -1)
[ -n "$FA" ] || { echo "*** no reference FASTA in /data/project/chureeratp/hg38/ref/"
                  echo "*** mpileup needs one. ls that directory and tell me."; exit 1; }
echo "reference: $FA"
[ -s "${FA}.fai" ] || samtools faidx "$FA"

echo
echo "############################################################"
echo "#####  0) discover files and map samples to cohorts"
echo "############################################################"
# On resume the sample list MUST be byte-identical to the one the existing chunk VCFs
# were built from, otherwise the merge silently mixes two different sample orders.
# Reusing the file on disk is the only safe way to guarantee that.
if [ "$RESUME" = "1" ] && [ -s geno/samples.tsv ]; then
  echo "[resume] reusing geno/samples.tsv unchanged "\
"($(( $(wc -l < geno/samples.tsv) - 1 )) samples)"
  awk 'NR>1 {print $2}' geno/samples.tsv | sort | uniq -c | sort -rn \
    | awk '{printf "    TOTAL %-12s%5d\n", $2, $1}'
else
python3 - "$SUBSET" <<'PY' || exit 1
import glob, os, sys, collections
ROOT = "/data/project/chureeratp/RNA/HEART"
subset = int(sys.argv[1])

# The .ids files use TWO conventions -- GROUP_Cohort.ids (DCM_MAGNet.ids) and
# Cohort_group.ids (Brigham_hcm.ids). Taking the last token merges Brigham, Fuwai and
# Stanford into one fake cohort called "hcm", which would hide exactly the duplicates
# this script looks for. Resolve against the known cohort names instead, and print the
# file-by-file assignment so it can be audited before the long run.
KNOWN = ["MAGNet", "Colorado", "LBNL", "Heinig", "Brigham", "Fuwai", "Stanford",
         "Amsterdam", "Naples"]
LOW = {k.lower(): k for k in KNOWN}

def resolve(base):
    toks = [t.lower() for t in base.split("_")]
    for t in toks:
        if t in LOW:
            return LOW[t], "_".join(x for x in base.split("_") if x.lower() != t)
    for k in KNOWN:                      # fall back to substring
        if k.lower() in base.lower():
            return k, base
    return None, base

cohort, audit, unresolved = {}, [], []
for f in sorted(glob.glob(os.path.join(ROOT, "*.ids"))):
    base = os.path.basename(f)[:-4]
    if base.startswith(("nf_all", "magnet_all", "young_under25", "excl", "hcm_all",
                        "all_")):
        continue
    coh, grp = resolve(base)
    ids = [l.strip() for l in open(f) if l.strip()]
    if coh is None:
        unresolved.append((base, len(ids)))
        continue
    audit.append((base, coh, grp, len(ids)))
    for sid in ids:
        cohort.setdefault(sid, (coh, grp))

print(f"[info] cohort map from *.ids : {len(cohort)} samples")
print(f"    {'file':<26}{'-> cohort':<12}{'group':<10}{'n':>6}")
for base, coh, grp, n in sorted(audit, key=lambda r: (r[1], r[0])):
    print(f"    {base:<26}{coh:<12}{grp:<10}{n:>6}")
print()
for c, n in sorted(collections.Counter(c for c, _ in cohort.values()).items(),
                   key=lambda kv: -kv[1]):
    print(f"    TOTAL {c:<12}{n:>5}")
if unresolved:
    print()
    print("*** UNRESOLVED .ids files -- these samples are EXCLUDED. If any is a real")
    print("*** cohort, add its name to KNOWN and rerun:")
    for base, n in unresolved:
        print(f"      {base}  ({n} samples)")
if not cohort:
    print("*** FATAL: no *.ids resolved to a known cohort")
    raise SystemExit(1)

rows = []
no_bam = no_panel = 0
for s in sorted(cohort):
    d = os.path.join(ROOT, s)
    # panel VCF: small, per-sample, version-agnostic suffix match
    pv = sorted(glob.glob(os.path.join(d, "*_star.output.panel.vcf.gz")))
    # BAM: prefer the recalibrated one; NEVER a g.vcf
    bam = (sorted(glob.glob(os.path.join(d, "*_starAligned.bqsr.bam")))
           or sorted(glob.glob(os.path.join(d, "*Aligned.sortedByCoord.out.bam"))))
    if not bam:
        no_bam += 1
        continue
    if not pv:
        no_panel += 1
    c, g = cohort[s]
    rows.append((s, c, g, bam[0], pv[0] if pv else ""))
print(f"[info] samples with a BAM        : {len(rows)}")
print(f"[info] samples with a panel VCF  : {sum(1 for r in rows if r[4])}")
print(f"[info] no BAM                    : {no_bam}")
if not rows:
    print("*** FATAL: no BAMs found. Expected */*_starAligned.bqsr.bam")
    raise SystemExit(1)
missing_idx = [r[0] for r in rows
               if not (os.path.exists(r[3] + ".bai")
                       or os.path.exists(r[3][:-4] + ".bai"))]
if missing_idx:
    print(f"[warn] {len(missing_idx)} BAMs have no .bai, e.g. {missing_idx[:5]}")
    print("       mpileup needs the index; those samples will be skipped by bcftools.")

if subset:
    by = collections.defaultdict(list)
    for r in rows:
        by[r[1]].append(r)
    per = max(4, subset // max(len(by), 1))
    rows = [r for c in sorted(by) for r in by[c][:per]]
    print(f"[info] SUBSET={subset}: {len(rows)} samples, {per} per cohort (trial)")

with open("geno/samples.tsv", "w") as fh:
    fh.write("sample\tcohort\tgroup\tbam\tpanelvcf\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")
print(f"[write] geno/samples.tsv  ({len(rows)} samples)")
PY
fi
N=$(( $(wc -l < geno/samples.tsv) - 1 ))
echo "samples: $N"

echo
echo "############################################################"
echo "#####  1) site panel: common autosomal SNVs"
echo "############################################################"
# Same argument as step 0: chunk VCFs already on disk were called at the sites in
# geno/panel.tsv. Rebuilding the panel would make them incomparable, and because the
# panel is chosen from a sampled subset of VCFs it is not guaranteed to come out
# identical. On resume, reuse it or stop.
if [ "$RESUME" = "1" ] && [ -s geno/panel.tsv ]; then
  NS=$(nlines geno/panel.tsv)
  echo "[resume] reusing geno/panel.tsv unchanged ($NS sites)"
  [ -s geno/panel.bed ] || awk '{print $1"\t"$2"\t"$2}' geno/panel.tsv > geno/panel.bed
else
if [ "$RESUME" = "1" ]; then
  echo "*** RESUME=1 but geno/panel.tsv is missing. The chunk VCFs in geno/out (if any)"
  echo "*** were called at a panel that no longer exists, so they cannot be reused."
  echo "*** Start clean:  rm -rf geno && bash 27_genotype_concordance.sbatch"
  exit 1
fi
AUTO=$(printf "chr%s," $(seq 1 22) | sed 's/,$//')
awk -v n="$NPANEL" -v tot="$N" 'NR>1 && $5!="" {i++; if (i % (int(tot/n)+1)==0) print $5}' \
  geno/samples.tsv > geno/panel_vcfs.txt
NP=$(nlines geno/panel_vcfs.txt)
echo "panel VCFs sampled: $NP"
if [ "$NP" -lt 5 ]; then
  echo "*** too few panel VCFs; falling back to the full call sets"
  awk -v n="$NPANEL" -v tot="$N" 'NR>1 {i++; if (i % (int(tot/n)+1)==0) {
        sub(/\.panel/,"",$5); print $5}}' geno/samples.tsv > geno/panel_vcfs.txt
  NP=$(nlines geno/panel_vcfs.txt)
  echo "fallback VCFs sampled: $NP"
  [ "$NP" -ge 5 ] || { echo "*** cannot build a panel"; exit 1; }
fi
: > geno/sites_raw.txt
while read -r v; do
  bcftools view -H -m2 -M2 -v snps -r "$AUTO" "$v" 2>/dev/null | cut -f1,2
done < geno/panel_vcfs.txt >> geno/sites_raw.txt
echo "raw site observations: $(wc -l < geno/sites_raw.txt)"
# variant in BAND_LO-BAND_HI of the sampled VCFs = common polymorphism, not a rare or a
# recurrent-artefact site
sort geno/sites_raw.txt | uniq -c \
  | awk -v np="$NP" -v lo="$BAND_LO" -v hi="$BAND_HI" \
        '$1 >= np*lo && $1 <= np*hi {print $2"\t"$3}' \
  | sort -k1,1V -k2,2n | awk -v k="$NSITES" 'NR<=k' > geno/panel.tsv
NS=$(nlines geno/panel.tsv)
echo "panel sites (variant in ${BAND_LO}-${BAND_HI} of $NP VCFs, cap $NSITES): $NS"
if [ "$NS" -eq "$NSITES" ]; then
  echo "  (the NSITES cap IS binding -- raising it would give more sites)"
else
  echo "  (the NSITES cap is NOT binding -- the band sets the count; widen BAND_LO/BAND_HI"
  echo "   to get more sites, raising NSITES alone changes nothing)"
fi
if [ "$NS" -lt 300 ]; then
  echo "*** only $NS sites -- identity needs ~100+ informative ones after filtering."
  echo "*** retry with a wider band, e.g.  BAND_LO=0.03 BAND_HI=0.90 NPANEL=100 sbatch ..."
  exit 1
fi
awk '{print $1"\t"$2"\t"$2}' geno/panel.tsv > geno/panel.bed
fi

echo
echo "############################################################"
echo "#####  2) genotype from the BAMs at those sites"
echo "############################################################"
# Dedicated directories, wiped each run. The previous version renamed every file
# matching geno/chunk_* by appending .txt, which swept up leftovers from an earlier
# run (chunk_000.mpileup.err) into the job list -- mpileup then ran on an error log.
# chunks/ and names/ are rebuilt deterministically from samples.tsv, so wiping them is
# always safe. out/ holds hours of genotyping and is preserved when RESUME=1.
rm -rf geno/chunks geno/names geno/logs
mkdir -p geno/chunks geno/names geno/logs geno/out
if [ "$RESUME" != "1" ]; then
  rm -rf geno/out
  mkdir -p geno/out
else
  # A chunk killed between mpileup and reheader leaves bams_NNN.raw.vcf.gz behind. That
  # file matches the bams_*.vcf.gz merge glob but still carries BAM PATHS as sample
  # names, so merging it would inject a duplicate chunk under unusable names. Delete
  # every stale intermediate before deciding what is done.
  ST=$(ls geno/out/bams_*.raw.vcf.gz 2>/dev/null | wc -l)
  [ "$ST" -gt 0 ] && echo "[resume] discarding $ST half-written chunk(s)" \
    && rm -f geno/out/bams_*.raw.vcf.gz
  # count only chunks that are BOTH written and indexed -- the same test the worker
  # applies, so this number matches the number of "skip" lines below it
  ND=0
  for v in geno/out/bams_*.vcf.gz; do
    [ -s "$v" ] && [ -s "${v}.tbi" ] && ND=$((ND + 1))
  done
  echo "[resume] complete chunks already on disk: $ND"
fi
awk 'NR>1 {print $4}' geno/samples.tsv > geno/all_bams.txt
# output sample names, in the same order as the bam list
awk 'NR>1 {print $1}' geno/samples.tsv > geno/all_names.txt
split -l "$CHUNK" -d -a 3 geno/all_bams.txt  geno/chunks/bams_
split -l "$CHUNK" -d -a 3 geno/all_names.txt geno/names/names_
NC=$(ls geno/chunks/bams_* 2>/dev/null | wc -l)
NN=$(ls geno/names/names_* 2>/dev/null | wc -l)
[ "$NC" -eq "$NN" ] || { echo "*** chunk/name mismatch ($NC vs $NN)"; exit 1; }
echo "chunks of up to $CHUNK BAMs: $NC   (JOBS=$JOBS in parallel)"
echo "  bam lists: $(ls geno/chunks/bams_* | tr '\n' ' ')"

cat > geno/_one_chunk.sh <<'EOS'
#!/bin/bash
set -u
c="$1"; FA="$2"
b=$(basename "$c")                     # bams_000
n="geno/names/${b/bams_/names_}"
e="geno/logs/${b}.err"
o="geno/out/${b}.vcf.gz"
[ -s "$n" ] || { echo "  FAIL $b: no matching names file" ; exit 1; }
# A finished chunk has both the VCF and its index. A VCF without an index is a chunk
# that was killed mid-write -- redo it rather than trust it.
if [ -s "$o" ] && [ -s "${o}.tbi" ]; then
  echo "  skip $b  (already done, $(bcftools view -H "$o" 2>/dev/null | wc -l) sites)"
  exit 0
fi
rm -f "$o" "${o}.tbi"
bcftools mpileup -f "$FA" -R geno/panel.tsv -b "$c" \
    -q 10 -Q 15 -I -a FORMAT/DP --ignore-RG 2>"$e" \
  | bcftools call -m -Oz -o "geno/out/${b}.raw.vcf.gz" 2>>"$e"
[ -s "geno/out/${b}.raw.vcf.gz" ] || { echo "  FAIL $b: mpileup/call produced nothing (see $e)"; exit 1; }
bcftools reheader -s "$n" -o "$o" "geno/out/${b}.raw.vcf.gz" 2>>"$e" \
  || { echo "  FAIL $b: reheader (see $e)"; exit 1; }
bcftools index -f -t "$o" 2>>"$e"
rm -f "geno/out/${b}.raw.vcf.gz"
echo "  done $b  $(bcftools view -H "$o" 2>/dev/null | wc -l) sites, $(nlines_ "$c") bams"
EOS
# nlines_ for the subshell
sed -i '2i nlines_ () { awk "NF" "$1" 2>/dev/null | wc -l; }' geno/_one_chunk.sh
chmod +x geno/_one_chunk.sh
ls geno/chunks/bams_* | xargs -P "$JOBS" -I{} geno/_one_chunk.sh {} "$FA"

# grep -v '\.raw\.' is load-bearing: see the RESUME note above.
ls geno/out/bams_*.vcf.gz 2>/dev/null | grep -v '\.raw\.' > geno/merge_list.txt \
  || : > geno/merge_list.txt
NM=$(nlines geno/merge_list.txt)
echo "chunk VCFs produced: $NM / $NC"
if [ "$NM" -lt "$NC" ]; then
  echo "*** some chunks failed. First errors:"; head -8 geno/logs/*.err 2>/dev/null | head -25
fi
[ "$NM" -ge 1 ] || { echo "*** no genotypes produced"; exit 1; }
if [ "$NM" -eq 1 ]; then
  cp "$(cat geno/merge_list.txt)" geno/merged.vcf.gz
else
  bcftools merge -m none -l geno/merge_list.txt -Oz -o geno/merged.vcf.gz \
    2>geno/merge.err || { echo "merge failed:"; tail -5 geno/merge.err; exit 1; }
fi
bcftools index -f -t geno/merged.vcf.gz
echo "merged: $(bcftools view -h geno/merged.vcf.gz | grep -m1 '^#CHROM' | awk '{print NF-9}') samples,"\
"$(bcftools view -H geno/merged.vcf.gz | wc -l) sites"

echo
echo "############################################################"
echo "#####  3+4) all-pairs concordance and the verdict"
echo "############################################################"
bcftools view -h geno/merged.vcf.gz | grep -m1 '^#CHROM' | cut -f10- > geno/gt.samples
# GT and DP, one line per site
bcftools view -H geno/merged.vcf.gz | cut -f9,10- > geno/gt.txt

MINDP=$MINDP MINSHARED=$MINSHARED python3 - <<'PY'
import numpy as np, pandas as pd, itertools, os

MINDP = int(os.environ.get("MINDP", "6"))
MINSHARED = int(os.environ.get("MINSHARED", "200"))
samples = open("geno/gt.samples").readline().rstrip("\n").split("\t")
meta = pd.read_csv("geno/samples.tsv", sep="\t").set_index("sample")
coh = {s: (meta.loc[s, "cohort"] if s in meta.index else "?") for s in samples}

CODE = {"0/0": 0, "0|0": 0, "0/1": 1, "0|1": 1, "1|0": 1, "1/1": 2, "1|1": 2}
gts, dps = [], []
for line in open("geno/gt.txt"):
    f = line.rstrip("\n").split("\t")
    fmt = f[0].split(":")
    gi = fmt.index("GT") if "GT" in fmt else 0
    di = fmt.index("DP") if "DP" in fmt else None
    g, d = [], []
    for x in f[1:]:
        p = x.split(":")
        g.append(CODE.get(p[gi] if gi < len(p) else "./.", -1))
        if di is not None and di < len(p) and p[di].isdigit():
            d.append(int(p[di]))
        else:
            d.append(0 if di is not None else MINDP)
    gts.append(g); dps.append(d)
G = np.array(gts, dtype=np.int8)
D = np.array(dps, dtype=np.int32)
print(f"[info] {G.shape[0]} sites x {G.shape[1]} samples")

call = (G >= 0) & (D >= MINDP)
print(f"[info] call rate at DP>={MINDP}: {call.mean():.3f}")
G = np.where(call, G, -1)

nonref = ((G == 1) | (G == 2)).sum(axis=1)
ncall = call.sum(axis=1)
with np.errstate(invalid="ignore", divide="ignore"):
    frac = np.where(ncall > 0, nonref / np.maximum(ncall, 1), 0.0)
# 30%, not 50%: with 670 samples spanning cohorts of different expression, a
# 50% call-rate floor discards sites that are perfectly usable for the pairs that
# do share them. Per-pair power is enforced by MINSHARED instead.
keep = (ncall >= 0.30 * len(samples)) & (frac >= 0.10) & (frac <= 0.90)
G, call = G[keep], call[keep]
print(f"[info] informative sites (called in >=30% of samples, 10-90% non-ref): "
      f"{G.shape[0]}")
if G.shape[0] < 100:
    raise SystemExit("[fatal] <100 informative sites. Rerun with NSITES=20000 "
                     "NPANEL=100, or lower MINDP.")

res, skipped = [], 0
for i, j in itertools.combinations(range(len(samples)), 2):
    m = call[:, i] & call[:, j]
    k = int(m.sum())
    if k < MINSHARED:
        skipped += 1
        continue
    res.append((samples[i], samples[j], coh[samples[i]], coh[samples[j]], k,
                float((G[m, i] == G[m, j]).mean())))
R = pd.DataFrame(res, columns=["s1", "s2", "cohort1", "cohort2", "n_sites",
                               "concordance"])
if R.empty:
    raise SystemExit("[fatal] no pair shared >=50 called sites")
R["cross_project"] = R.cohort1 != R.cohort2
R.sort_values("concordance", ascending=False).to_csv(
    "geno/concordance_all_pairs.tsv", sep="\t", index=False, float_format="%.4f")
print(f"[write] geno/concordance_all_pairs.tsv  ({len(R)} pairs, "
      f"{int(R.cross_project.sum())} cross-project)")
print(f"[info] pairs skipped for sharing <{MINSHARED} called sites: {skipped}")
print(f"[info] shared sites per compared pair: median {int(R.n_sites.median())}, "
      f"min {int(R.n_sites.min())}, max {int(R.n_sites.max())}")
if R.n_sites.median() < 400:
    print("[warn] thin overlap. A pair resting on a few hundred sites is noisy and")
    print("       drives the unrelated maximum upward. The remedy is a WIDER BAND")
    print("       (BAND_LO/BAND_HI) or a lower MINDP -- NOT a larger NSITES, which was")
    print("       not the binding constraint. Raw concordance is also ancestry-sensitive;")
    print("       28_identity_metrics.py replaces it with KING kinship and IBS0, which")
    print("       separate duplicates from unrelated pairs far more cleanly.")

print()
print("CONCORDANCE DISTRIBUTION")
h, e = np.histogram(R.concordance, bins=np.arange(0, 1.05, 0.05))
for c, lo in zip(h, e[:-1]):
    print(f"  {lo:.2f}-{lo+0.05:.2f} {c:>9}  {'#'*min(60,int(60*c/max(h.max(),1)))}")

# data-driven threshold: the bulk is unrelated pairs; take a wide margin above it
bulk = R.concordance[R.concordance <= R.concordance.quantile(0.99)]
auto = min(0.90, max(0.80, bulk.mean() + 8 * bulk.std()))
print(f"\n  unrelated bulk: mean {bulk.mean():.3f}  sd {bulk.std():.3f}")
print(f"  median {R.concordance.median():.3f}   max {R.concordance.max():.3f}   "
      f"cross-project max {R[R.cross_project].concordance.max():.3f}")
print(f"  data-driven threshold (bulk mean + 8 sd, capped to [0.80,0.90]): {auto:.3f}")

THR = auto
for t in sorted({0.85, round(THR, 3)}):
    x = R[R.concordance >= t]
    xc = x[x.cross_project]
    print(f"\n  >= {t:.3f} : {len(x)} pairs, {len(xc)} cross-project")
    for _, r in xc.head(25).iterrows():
        print(f"      {r.s1} ({r.cohort1})  vs  {r.s2} ({r.cohort2})  "
              f"conc={r.concordance:.3f} / {r.n_sites} sites")

print()
print("=" * 78)
cross = R[R.cross_project & (R.concordance >= THR)]
within = R[(~R.cross_project) & (R.concordance >= THR)]
ns = G.shape[0]
if len(cross) == 0:
    print("VERDICT: NO cross-bioproject duplicates. Independence verified.")
    print("\nMethods sentence:")
    print(f"  'Independence of samples across bioprojects was verified by genotype")
    print(f"   concordance. Genotypes were called with bcftools mpileup/call from the")
    print(f"   recalibrated alignments at {ns} common autosomal biallelic SNVs")
    print(f"   (minimum depth {MINDP}; pairs sharing at least {MINSHARED} called")
    print(f"   sites), and concordance computed for all {len(R)} sample pairs.")
    print(f"   No cross-cohort pair exceeded {THR:.2f}")
    print(f"   concordance (maximum {R[R.cross_project].concordance.max():.3f};")
    print(f"   unrelated pairs {bulk.mean():.3f} +/- {bulk.std():.3f}), against >0.95")
    print(f"   expected for the same individual.'")
else:
    print(f"*** VERDICT: {len(cross)} CROSS-PROJECT PAIR(S) at >= {THR:.3f}.")
    print("*** Same individual in two bioprojects. Remove each duplicate from ONE")
    print("*** cohort (keep it where it contributes more, usually the larger group),")
    print("*** rerun phase 2 for the affected contrast, and state the exclusion.")
    print("*** Until then the independent-replication claim is overstated.")
    cross.to_csv("geno/DUPLICATES_cross_project.tsv", sep="\t", index=False,
                 float_format="%.4f")
    print("*** -> geno/DUPLICATES_cross_project.tsv")
if len(within):
    print(f"\nnote: {len(within)} within-project pair(s) >= {THR:.3f} -- technical")
    print("replicates or re-sequenced samples. Not an independence problem, but they")
    print("inflate that cohort's effective n; drop one of each pair.")
    within.to_csv("geno/duplicates_within_project.tsv", sep="\t", index=False,
                  float_format="%.4f")
print("=" * 78)
PY

# Raw concordance is ancestry-sensitive: the unrelated bulk has a real spread because
# two people who share ancestry share more genotypes, and with 670 samples the maximum
# of ~224,000 unrelated pairs is pushed up into the range a duplicate would occupy.
# 28 recomputes KING-robust kinship and IBS0 from the SAME merged VCF -- both are
# designed to be invariant to population structure. It costs seconds, not hours, and
# it is what should go in the methods. Run it on its own any time to re-analyse.
if [ -s 28_identity_metrics.py ]; then
  echo
  echo "############################################################"
  echo "#####  5) ancestry-robust identity (KING kinship + IBS0)"
  echo "############################################################"
  python3 28_identity_metrics.py --mindp "$MINDP" --min-shared "$MINSHARED"
else
  echo
  echo "[note] 28_identity_metrics.py not found. Raw concordance alone is"
  echo "       ancestry-sensitive -- copy 28 in and run it before quoting a verdict."
fi
date
