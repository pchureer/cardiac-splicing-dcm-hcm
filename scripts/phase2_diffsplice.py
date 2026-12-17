#!/usr/bin/env python3
"""
Phase 2: covariate-adjusted differential splicing from rMATS-turbo output.
Fits per event  PSI ~ disease + sex + age + RIN  via plain-numpy OLS (no statsmodels),
takes the disease coefficient p-value, BH-FDR genome-wide.

Usage:
  phase2_diffsplice.py --mats SE.MATS.JCEC.txt --b1 dcm_bams.txt --b2 nf_bams.txt \
     --cov magnet_covariates.tsv --min-samples 20 --out se_adjusted
cov: sample<TAB>disease<TAB>sex<TAB>age<TAB>RIN<TAB>pool  ; IncLevel1=group1(b1), IncLevel2=group2(b2)
"""
import argparse, re, sys
import numpy as np, pandas as pd
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--mats", required=True)
ap.add_argument("--b1", required=True); ap.add_argument("--b2", required=True)
ap.add_argument("--cov", required=True)
ap.add_argument("--min-samples", type=int, default=20)
ap.add_argument("--group1", default="DCM"); ap.add_argument("--group2", default="NF")
ap.add_argument("--out", default="adjusted")
a = ap.parse_args()

def ids(path):
    return [ (re.search(r'(SRR\d+|SAMEA\d+)', p) or [None,p])[0] if re.search(r'(SRR\d+|SAMEA\d+)',p)
             else p for p in open(path).read().strip().split(",") ]
def ids2(path):
    out=[]
    for p in open(path).read().strip().split(","):
        m=re.search(r'(SRR\d+|SAMEA\d+)',p); out.append(m.group(1) if m else p)
    return out
order = ids2(a.b1) + ids2(a.b2)

cov = pd.read_csv(a.cov, sep="\t", header=None,
                  names=["sample","disease","sex","age","RIN","pool"]).set_index("sample")
cov["age"]=pd.to_numeric(cov["age"],errors="coerce"); cov["RIN"]=pd.to_numeric(cov["RIN"],errors="coerce")

def ols_disease_p(y, X):
    # returns (beta_disease, p_disease); disease is column index 1 in X
    XtX = X.T@X
    try: XtXinv = np.linalg.inv(XtX)
    except np.linalg.LinAlgError: return None
    beta = XtXinv@X.T@y
    resid = y - X@beta
    dof = len(y)-X.shape[1]
    if dof<=0: return None
    s2 = (resid@resid)/dof
    se = np.sqrt(np.diag(s2*XtXinv))
    t = beta[1]/se[1]
    p = 2*stats.t.sf(abs(t),dof)
    return beta[1], p

mats = pd.read_csv(a.mats, sep="\t")
print(f"{len(mats)} events; {len(order)} samples", file=sys.stderr)

def parse(s): return [np.nan if x in ("NA","") else float(x) for x in str(s).split(",")]

rows=[]
for _,row in mats.iterrows():
    psi = parse(row["IncLevel1"]) + parse(row["IncLevel2"])
    if len(psi)!=len(order): continue
    d = pd.DataFrame({"PSI":psi}, index=order).join(cov).dropna(subset=["PSI","age","RIN","sex","disease"])
    d = d[d.disease.isin([a.group1,a.group2])]
    if (d.disease==a.group1).sum()<a.min_samples or (d.disease==a.group2).sum()<a.min_samples: continue
    if d["PSI"].nunique()<3: continue
    # design: intercept, disease(1=group1), sex(1=Male), age, RIN
    dis = (d.disease==a.group1).astype(float).values
    sexm= (d.sex.astype(str).str.startswith("M")).astype(float).values
    X = np.column_stack([np.ones(len(d)), dis, sexm, d.age.values, d.RIN.values])
    y = d.PSI.values
    r = ols_disease_p(y,X)
    if r is None: continue
    beta,p = r
    dpsi_raw = d.loc[d.disease==a.group1,"PSI"].mean()-d.loc[d.disease==a.group2,"PSI"].mean()
    # coordinate column name varies by event type (SE/MXE/A3SS/A5SS/RI)
    def coord(r, keys):
        for k in keys:
            if k in r.index: return int(r[k])
        return -1
    es = coord(row, ["exonStart_0base","1stExonStart_0base","longExonStart_0base","riExonStart_0base"])
    ee = coord(row, ["exonEnd","1stExonEnd","longExonEnd","riExonEnd"])
    rows.append((row["GeneID"],row["geneSymbol"],row["chr"],es,ee,len(d),dpsi_raw,beta,p))

res=pd.DataFrame(rows,columns=["GeneID","gene","chr","exonStart","exonEnd","n","dPSI_raw","dPSI_adj","pvalue"])
# BH FDR
res=res.sort_values("pvalue").reset_index(drop=True)
m=len(res); res["FDR"]=(res["pvalue"]*m/(res.index+1)).clip(upper=1.0)
res["FDR"]=res["FDR"][::-1].cummin()[::-1]
res.to_csv(f"{a.out}.all_events.tsv",sep="\t",index=False)

sig=res[res.FDR<0.05]
print("="*60)
print(f"events tested: {len(res)}   sig FDR<0.05: {len(sig)}   (|adj dPSI|>=0.10: {(sig.dPSI_adj.abs()>=0.10).sum()})")
print("\n--- top 20 covariate-adjusted events ---")
print(res.head(20)[["gene","chr","exonStart","dPSI_raw","dPSI_adj","pvalue","FDR"]].to_string(index=False))
rbm20=["TTN","CAMK2D","LDB3","LMO7","PDLIM3","CACNA1C","TNNT2","FHOD3","MLIP","IMMT","CAMK2G","OBSCN","DTNA","NEXN","SORBS1","SPEN","RYR2","TPM1"]
print("\n--- RBM20-target genes ---")
print(res[res.gene.isin(rbm20)].sort_values("pvalue").head(25)[["gene","chr","exonStart","dPSI_adj","pvalue","FDR"]].to_string(index=False))
print(f"\nTTN: {(res.gene=='TTN').sum()} tested, {((res.gene=='TTN')&(res.FDR<0.05)).sum()} sig")
print(f"wrote {a.out}.all_events.tsv"); print("="*60)
