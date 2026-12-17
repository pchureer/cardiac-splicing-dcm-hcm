#!/usr/bin/env bash
# rebuild_hcm_covariates.sh -- find the HCM sample metadata and rebuild
# hcm_nf_covariates.tsv (28 HCM + 166 NF = 194 rows, headerless, 6 columns).
#
# Run with no arguments: it searches for files containing the HCM accessions.
#   bash rebuild_hcm_covariates.sh
# Then run with the file it found:
#   bash rebuild_hcm_covariates.sh /path/to/pheno_file.tsv
#
# It NEVER writes to hcm_nf_covariates.tsv until every check passes, and it
# backs up whatever is there first.

set -uo pipefail
ROOT=/data/project/chureeratp/RNA/HEART
cd "$ROOT"

SRC="${1:-}"

if [ -z "$SRC" ]; then
  echo "=== searching for files that contain the HCM sample accessions ==="
  S1=$(head -1 HCM_MAGNet.ids)
  S2=$(sed -n '2p' HCM_MAGNet.ids)
  echo "looking for $S1 and $S2 ..."
  echo
  # any text file in the project dir mentioning both
  for f in $(ls -1 *.tsv *.txt *.csv 2>/dev/null); do
    if grep -q "$S1" "$f" 2>/dev/null && grep -q "$S2" "$f" 2>/dev/null; then
      n=$(grep -c . "$f")
      printf "  %-40s %s lines\n" "$f" "$n"
      echo "      header: $(head -1 "$f" | cut -c1-160)"
      echo "      $S1 row: $(grep -m1 "$S1" "$f" | cut -c1-160)"
      echo
    fi
  done
  echo "=== also checking one level up and any pheno-ish filenames ==="
  find .. -maxdepth 2 -type f \( -name "*pheno*" -o -name "*Pheno*" -o -name "*meta*" \
       -o -name "*sample*" -o -name "*covariate*" \) 2>/dev/null | head -20
  echo
  echo "=== old job logs may still contain the file contents ==="
  grep -l "$S1" *.out 2>/dev/null | head -10
  echo
  echo "Pick the file that has sex/age/RIN for the HCM samples, then rerun:"
  echo "  bash rebuild_hcm_covariates.sh <that file>"
  exit 0
fi

[ -s "$SRC" ] || { echo "no such file: $SRC"; exit 1; }

python3 - "$SRC" <<'PY'
import csv, sys, os, shutil, re

src = sys.argv[1]
ids = [l.strip() for l in open("HCM_MAGNet.ids") if l.strip()]

# sniff delimiter
with open(src) as fh:
    head = fh.readline()
delim = "\t" if head.count("\t") >= head.count(",") else ","

rows = list(csv.reader(open(src), delimiter=delim))
if not rows:
    sys.exit("empty source file")
hdr = [h.strip() for h in rows[0]]
has_header = not re.match(r"^(SRR|ERR|SAMEA|SAMN)\d+", hdr[0])

def find(*names):
    if not has_header:
        return None
    low = [h.lower() for h in hdr]
    for n in names:
        if n.lower() in low:
            return low.index(n.lower())
    return None

ci = {
    "id":   find("run_accession", "run", "sample", "srr", "sample_id") or 0,
    "sex":  find("gender", "sex"),
    "age":  find("age"),
    "rin":  find("rin"),
    "pool": find("library.pool", "library_pool", "librarypool", "pool", "batch",
                 "flowcell", "lane"),
}
dname = "TAB" if delim == "\t" else "COMMA"
print(f"[info] delimiter={dname}  header={has_header}")
print(f"[info] column map: {ci}")
missing_cols = [k for k, v in ci.items() if v is None and k != "pool"]
if missing_cols:
    sys.exit(f"[fatal] could not locate columns {missing_cols} in {hdr}")

body = rows[1:] if has_header else rows
by_id = {}
for r in body:
    if len(r) <= max(v for v in ci.values() if v is not None):
        continue
    by_id[r[ci["id"]].strip()] = r

found, missing = [], []
for s in ids:
    r = by_id.get(s)
    if r is None:
        missing.append(s)
        continue
    sex = r[ci["sex"]].strip()
    sex = "Male" if sex.upper().startswith("M") else ("Female" if sex.upper().startswith("F") else sex)
    age = r[ci["age"]].strip() or "NA"
    rin = r[ci["rin"]].strip() or "NA"
    pool = r[ci["pool"]].strip() if ci["pool"] is not None else "NA"
    found.append([s, "HCM", sex, age, rin, pool or "NA"])

print(f"[info] HCM samples found in source: {len(found)} / {len(ids)}")

# cross-check: does the source file agree that these 28 are HCM?
eti = find("etiology", "phenotype", "disease")
if eti is not None:
    labs = {}
    for s in ids:
        r = by_id.get(s)
        if r is not None and len(r) > eti:
            labs[r[eti].strip()] = labs.get(r[eti].strip(), 0) + 1
    print(f"[info] etiology labels for those 28 in the source: {labs}")
    if len(labs) > 1 or not any("HCM" in k.upper() or "HYPERTROPH" in k.upper()
                                for k in labs):
        print("[warn] the source file does not label all 28 as HCM -- check "
              "HCM_MAGNet.ids against the etiology column before proceeding")

# cross-check: do the NF rows in magnet_covariates.tsv agree with this source?
nf_src_mismatch = []
for line in open("magnet_covariates.tsv"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 5 or f[1].strip() != "NF":
        continue
    r = by_id.get(f[0].strip())
    if r is None:
        continue
    src_age = r[ci["age"]].strip()
    try:
        if abs(float(src_age) - float(f[3])) > 0.51:
            nf_src_mismatch.append((f[0], f[3], src_age))
    except ValueError:
        pass
print(f"[info] NF age disagreements between magnet_covariates.tsv and source: "
      f"{len(nf_src_mismatch)}")
if nf_src_mismatch[:5]:
    print(f"       e.g. {nf_src_mismatch[:5]}")
if missing:
    print(f"[warn] MISSING: {missing}")
if len(found) < len(ids):
    sys.exit("[fatal] not all 28 HCM samples have metadata -- do not build a partial file")

nf = [l.rstrip("\n").split("\t") for l in open("magnet_covariates.tsv")
      if l.strip() and l.split("\t")[1].strip() == "NF"]
print(f"[info] NF rows from magnet_covariates.tsv: {len(nf)}")
if len(nf) != 166:
    sys.exit(f"[fatal] expected 166 NF rows, got {len(nf)}")

out = "hcm_nf_covariates.tsv"
if os.path.exists(out) and os.path.getsize(out) > 0:
    shutil.copy(out, out + ".bak")
    print(f"[info] backed up existing {out} -> {out}.bak")

with open(out, "w") as fh:
    for r in found + nf:
        fh.write("\t".join(r) + "\n")

print(f"[write] {out}: {len(found)+len(nf)} rows (expect 194)")
print("\nfirst 3 HCM rows:")
for r in found[:3]:
    print("   " + "\t".join(r))
PY

echo
echo "=== final check ==="
wc -l hcm_nf_covariates.tsv
cut -f2 hcm_nf_covariates.tsv | sort | uniq -c
echo "sanity: any NA in age/RIN?"
awk -F'\t' '$4=="NA" || $5=="NA" {print "  "$1" "$2" age="$4" RIN="$5}' hcm_nf_covariates.tsv
