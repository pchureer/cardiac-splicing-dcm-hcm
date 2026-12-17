#!/usr/bin/env python3
"""
189_b7_tissue_source.py -- B7: what tissue are the HCM samples? Reads only; prints.

The manuscript says "failing myocardium" throughout and "left-ventricular and septal
samples" once. If the HCM replication cohorts (Brigham PRJNA675090, Fuwai PRJNA522931,
Stanford PRJNA747806) are septal myectomy tissue from obstructive HCM with preserved
ejection fraction, and the 28 MAGNet HCM hearts are explants at transplant, the
Limitations need a sentence and some "failing" wording needs "diseased". This script
looks in three places, from most to least authoritative:

  1. the ENA run/sample metadata already on disk (tables/*filereport*.tsv, samples.tsv)
     -- any column that names a tissue, sample title, description or source
  2. the cohort covariate files (magnet_covariates.tsv, hcm_nf_covariates.tsv)
  3. the ENA portal, live: study title + description, and the sample attributes
     (tissue, isolate, sample description) for one HCM sample per cohort.
     Skipped silently if the cluster has no outbound HTTPS.

Also prints, for B3, which composition score the "cell" model uses: the covariate
columns of magnet_covariates.tsv and every line of 03_rbm20_psi_correlation.py and
57_rbm20_margin_resolve.py that names a composition / cell-score column.

    python 189_b7_tissue_source.py 2>&1 | tee 189_b7_tissue_source.txt
"""
import glob
import json
import os
import re
import subprocess
import sys

import pandas as pd

ROOT = "/data/project/chureeratp/RNA/HEART"
os.chdir(ROOT)
pd.set_option("display.width", 200)
pd.set_option("display.max_colwidth", 120)

PROJECTS = {"MAGNet": "PRJNA595151", "Colorado": "PRJNA477855", "LBNL": "PRJNA522417",
            "Brigham": "PRJNA675090", "Fuwai": "PRJNA522931", "Stanford": "PRJNA747806"}
TISSUE_WORDS = re.compile(r"myectomy|septal|septum|explant|transplant|apex|apical|free wall|"
                          r"left ventric|LV\b|interventricular|biopsy|donor|non-failing|nonfailing|"
                          r"end-stage|ejection|LVEF|obstructive|HOCM", re.I)
NAME_HINT = re.compile(r"tissue|title|descr|source|isolate|organism_part|body_site|sample_name|"
                       r"library_name|alias|attribute|phenotype|diagnosis|group|condition", re.I)


def show_table(path, max_rows=12):
    try:
        t = pd.read_csv(path, sep="\t", low_memory=False, dtype=str)
    except Exception as e:
        print(f"  [skip] {path}: {e}")
        return
    cols = [c for c in t.columns if NAME_HINT.search(c)]
    print(f"\n--- {path}: {len(t)} rows; columns {list(t.columns)[:25]}{' ...' if len(t.columns) > 25 else ''}")
    if not cols:
        print("  no tissue/title/description-like column")
    for c in cols:
        vals = t[c].dropna().astype(str)
        uniq = vals.unique()
        print(f"  [{c}] {len(uniq)} distinct; first {min(max_rows, len(uniq))}:")
        for v in uniq[:max_rows]:
            print("     ", v[:160])
        hits = sorted({m.group(0).lower() for v in vals for m in TISSUE_WORDS.finditer(v)})
        if hits:
            print(f"     tissue words seen in this column: {hits}")


print("##### 1. ENA metadata already on disk")
for f in sorted(glob.glob("tables/*filereport*.tsv")) + sorted(glob.glob("*filereport*.tsv")):
    show_table(f)
for f in ("samples.tsv", "tables/samples.tsv", "deposit_pkg/tables/samples.tsv"):
    if os.path.isfile(f):
        show_table(f)
        break

print("\n\n##### 2. cohort covariate files")
for f in ("magnet_covariates.tsv", "hcm_nf_covariates.tsv"):
    if os.path.isfile(f):
        t = pd.read_csv(f, sep="\t", low_memory=False, dtype=str)
        print(f"\n--- {f}: {len(t)} rows; columns {list(t.columns)}")
        gcol = next((c for c in t.columns if c.lower() in ("group", "disease", "condition", "etiology", "dx")), None)
        if gcol:
            print(f"  groups [{gcol}]: {t[gcol].value_counts(dropna=False).to_dict()}")
        for c in t.columns:
            if NAME_HINT.search(c) and c != gcol:
                print(f"  [{c}] {t[c].dropna().unique()[:12]}")
    else:
        print(f"  {f}: not found")

print("\n\n##### 3. ENA portal, live (study description + one HCM sample's attributes per cohort)")


def ena(url, timeout=25):
    try:
        out = subprocess.run(["curl", "-s", "--max-time", str(timeout), url],
                             capture_output=True, text=True, check=True).stdout
        return out
    except Exception as e:
        return None


for coh, prj in PROJECTS.items():
    url = (f"https://www.ebi.ac.uk/ena/portal/api/search?result=study&query=study_accession%3D%22{prj}%22"
           f"&fields=study_accession,study_title,study_description&format=json")
    out = ena(url)
    if not out:
        print(f"  {coh} {prj}: no response (offline?)")
        continue
    try:
        rec = json.loads(out)
    except Exception:
        print(f"  {coh} {prj}: unparsable: {out[:120]}")
        continue
    for r in rec:
        d = (r.get("study_description") or "").replace("\n", " ")
        print(f"\n  {coh} {prj}: {r.get('study_title')}")
        print(f"    description: {d[:700]}{' ...' if len(d) > 700 else ''}")
        hits = sorted({m.group(0).lower() for m in TISSUE_WORDS.finditer(d)})
        print(f"    tissue words: {hits}")
    # sample attributes for up to 3 samples of this study
    url = (f"https://www.ebi.ac.uk/ena/portal/api/search?result=sample&query=study_accession%3D%22{prj}%22"
           f"&fields=sample_accession,sample_title,description,tissue_type,isolate,sample_alias&limit=3&format=json")
    out = ena(url)
    if out:
        try:
            for s in json.loads(out):
                print("    sample:", {k: (v or "")[:80] for k, v in s.items() if v})
        except Exception:
            print("    samples: unparsable")

print("\n\n##### B3 addendum: which composition score is the 'cell' model?")
if os.path.isfile("magnet_covariates.tsv"):
    print("  magnet_covariates.tsv columns:", list(pd.read_csv("magnet_covariates.tsv", sep="\t", nrows=1).columns))
for f in ("03_rbm20_psi_correlation.py", "57_rbm20_margin_resolve.py", "03_rbm20_psi.sbatch",
          "03b_rbm20_psi_techadj.sbatch", "71_cmfrac_score.py"):
    if not os.path.isfile(f):
        continue
    print(f"\n  {f}:")
    for i, line in enumerate(open(f, errors="replace"), 1):
        if re.search(r"cm_score|cmfrac|fib_score|cell_score|composition|five|nine|restricted|--cell|cell_cov|CELL", line) \
                and not line.lstrip().startswith("#"):
            print(f"    {i:4d}: {line.rstrip()[:150]}")
print("\n[done]")
