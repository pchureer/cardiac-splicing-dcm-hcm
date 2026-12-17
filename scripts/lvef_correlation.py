#!/usr/bin/env python3
"""
Within-DCM correlation of RBM20-program splicing (PSI) with LVEF (disease severity).
For each event, regress PSI ~ LVEF + sex + age + RIN across MAGNet DCM patients,
report the LVEF coefficient p-value; also partial Spearman (PSI vs LVEF).
This is the NON-circular test: does splicing track severity AMONG diseased hearts.

Usage:
 lvef_correlation.py --mats rmats_magnet/SE.MATS.JCEC.txt \
   --disc SE_adjusted.all_events.tsv --b1 dcm_bams.txt --cov magnet_covariates.tsv \
   --genes TTN,CAMK2D,LDB3,PDLIM3,DTNA,SORBS1,LMO7,MLIP,TNNT2 \
   --min-measured 30 --out se_lvef
--b1 = DCM bam list (defines IncLevel1 sample order); cov has LVEF? -> we read it from pheno instead
"""
import argparse, csv, re, numpy as np
from scipy import stats

ap=argparse.ArgumentParser()
ap.add_argument("--mats",required=True)
ap.add_argument("--disc",required=True)
ap.add_argument("--b1",required=True)      # DCM bam list, order == IncLevel1
ap.add_argument("--pheno",required=True)   # MAGNet withpheno (has LVEF col34? we locate by header)
ap.add_argument("--genes",default="TTN,CAMK2D,LDB3,PDLIM3,DTNA,SORBS1,LMO7,MLIP,TNNT2")
ap.add_argument("--fdr",type=float,default=0.05); ap.add_argument("--min-dpsi",type=float,default=0.10)
ap.add_argument("--min-measured",type=int,default=30)
ap.add_argument("--out",default="lvef")
a=ap.parse_args()
genes=set(a.genes.split(","))

# discovery-significant events (dedup, one per coord)
disc={}
for r in csv.DictReader(open(a.disc),delimiter="\t"):
    if r["gene"] not in genes: continue
    try: fdr=float(r["FDR"]); dp=float(r["dPSI_adj"])
    except: continue
    if fdr<a.fdr and abs(dp)>=a.min_dpsi:
        k=(r["chr"],r["exonStart"],r["exonEnd"])
        if k not in disc or abs(dp)>abs(disc[k][1]): disc[k]=(r["gene"],dp)

# DCM sample order from bam list
dcm_order=[ (re.search(r'(SRR\d+|SAMEA\d+)',p) or [None,None])[0] for p in open(a.b1).read().strip().split(",")]
dcm_order=[re.search(r'(SRR\d+|SAMEA\d+)',p).group(1) for p in open(a.b1).read().strip().split(",")]

# covariates incl LVEF from pheno (locate columns by header name)
ph={}
with open(a.pheno) as f:
    rd=csv.reader(f,delimiter="\t"); hdr=next(rd)
    def col(name,*alts):
        for n in (name,)+alts:
            if n in hdr: return hdr.index(n)
        return None
    ci={"run":col("run_accession"),"sex":col("gender","sex"),"age":col("age"),
        "rin":col("RIN","rin"),"lvef":col("LVEF","lvef"),"eti":col("etiology","phenotype")}
    for row in rd:
        s=row[ci["run"]]
        ph[s]=dict(sex=row[ci["sex"]], age=row[ci["age"]], rin=row[ci["rin"]],
                   lvef=row[ci["lvef"]], eti=row[ci["eti"]])

def num(x):
    try: return float(x)
    except: return np.nan
def parse(s): return [np.nan if x in ("NA","") else float(x) for x in s.split(",")]

def ols_lvef_p(y,X):
    XtX=X.T@X
    try: inv=np.linalg.inv(XtX)
    except: return None
    b=inv@X.T@y; res=y-X@b; dof=len(y)-X.shape[1]
    if dof<=0: return None
    s2=(res@res)/dof; se=np.sqrt(np.diag(s2*inv)); t=b[1]/se[1]
    return b[1], 2*stats.t.sf(abs(t),dof)

rows=[]
for r in csv.DictReader(open(a.mats),delimiter="\t"):
    def ck(r):
        for s,e in [("exonStart_0base","exonEnd"),("1stExonStart_0base","1stExonEnd")]:
            if s in r: return (r["chr"],str(r[s]),str(r[e]))
    k=ck(r)
    if k is None or k not in disc: continue
    psi=parse(r["IncLevel1"])
    if len(psi)!=len(dcm_order): continue
    # build DCM-only design with LVEF
    Y=[]; L=[]; SX=[]; AG=[]; RN=[]
    for s,p in zip(dcm_order,psi):
        m=ph.get(s); 
        if m is None or np.isnan(p): continue
        lv=num(m["lvef"]); ag=num(m["age"]); rn=num(m["rin"])
        if np.isnan(lv) or np.isnan(ag) or np.isnan(rn): continue
        Y.append(p); L.append(lv); SX.append(1.0 if str(m["sex"]).startswith("M") else 0.0); AG.append(ag); RN.append(rn)
    if len(Y)<a.min_measured: continue
    Y=np.array(Y); X=np.column_stack([np.ones(len(Y)),np.array(L),np.array(SX),np.array(AG),np.array(RN)])
    r2=ols_lvef_p(Y,X)
    if r2 is None: continue
    beta,p=r2
    rho,_=stats.spearmanr(Y,L)
    rows.append((disc[k][0],k[0],k[1],disc[k][1],len(Y),beta,rho,p))

import numpy as np
res=sorted(rows,key=lambda x:x[7])
# BH FDR
m=len(res); out=[]
for i,(g,ch,pos,ddp,n,beta,rho,p) in enumerate(res):
    fdr=min(1.0,p*m/(i+1)); out.append((g,ch,pos,ddp,n,beta,rho,p,fdr))
# monotone
for i in range(len(out)-2,-1,-1):
    out[i]=out[i][:8]+(min(out[i][8],out[i+1][8]),)

print("="*60)
print(f"RBM20-program events tested within DCM (n>= {a.min_measured}): {len(out)}")
sig=[o for o in out if o[8]<0.05]
print(f"significant PSI~LVEF (FDR<0.05, covariate-adjusted): {len(sig)}")
print("\ntop events (PSI vs LVEF within DCM):")
print(f"{'gene':8s} {'chr':5s} {'pos':>10s} {'discdPSI':>9s} {'n':>4s} {'LVEF_beta':>10s} {'rho':>6s} {'p':>10s} {'FDR':>10s}")
for g,ch,pos,ddp,n,beta,rho,p,fdr in out[:25]:
    print(f"{g:8s} {ch:5s} {pos:>10s} {ddp:>+9.3f} {n:>4d} {beta:>+10.4f} {rho:>+6.2f} {p:>10.2e} {fdr:>10.2e}")
# write
with open(f"{a.out}.lvef_events.tsv","w") as f:
    f.write("gene\tchr\tpos\tdisc_dPSI\tn\tLVEF_beta\trho\tp\tFDR\n")
    for o in out: f.write("\t".join(map(str,o))+"\n")
print(f"\nwrote {a.out}.lvef_events.tsv")
print("="*60)
