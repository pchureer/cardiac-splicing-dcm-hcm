#!/usr/bin/env python3
import argparse, csv, numpy as np
from scipy import stats

ap=argparse.ArgumentParser()
ap.add_argument("--disc",required=True); ap.add_argument("--rep",required=True)
ap.add_argument("--n-dcm",type=int,default=0)
ap.add_argument("--genes",default="TTN,CAMK2D,LDB3,PDLIM3,DTNA,SORBS1,LMO7,MLIP,TNNT2,NEXN,TPM1")
ap.add_argument("--fdr",type=float,default=0.05)
ap.add_argument("--min-dpsi",type=float,default=0.10)      # discovery effect floor
ap.add_argument("--min-rep-dpsi",type=float,default=0.05)  # replication must show a real change
ap.add_argument("--min-measured",type=int,default=3)
ap.add_argument("--label",default="REP")
a=ap.parse_args()
genes=set(a.genes.split(","))

# discovery: dedup to one row per coordinate, keep max |dPSI_adj|
disc={}
for r in csv.DictReader(open(a.disc),delimiter="\t"):
    if r["gene"] not in genes: continue
    try: fdr=float(r["FDR"]); dp=float(r["dPSI_adj"])
    except: continue
    if fdr<a.fdr and abs(dp)>=a.min_dpsi:
        k=(r["chr"],r["exonStart"],r["exonEnd"])
        if k not in disc or abs(dp)>abs(disc[k][1]): disc[k]=(r["gene"],dp)

def coordkey(r):  # tolerant across event types
    for s,e in [("exonStart_0base","exonEnd"),("1stExonStart_0base","1stExonEnd"),
                ("longExonStart_0base","longExonEnd"),("riExonStart_0base","riExonEnd")]:
        if s in r: return (r["chr"],str(r[s]),str(r[e]))
    return None
def mean_nonNA(s):
    v=[float(x) for x in s.split(",") if x!="NA"]; return (np.mean(v),len(v)) if v else (np.nan,0)

# replication: dedup to one row per coord (largest |rep dPSI| among measured)
rep={}
for r in csv.DictReader(open(a.rep),delimiter="\t"):
    k=coordkey(r)
    if k is None or k not in disc: continue
    m1,n1=mean_nonNA(r["IncLevel1"]); m2,n2=mean_nonNA(r["IncLevel2"])
    if n1<a.min_measured or n2<a.min_measured: continue
    rdp=m1-m2
    if k not in rep or abs(rdp)>abs(rep[k][0]): rep[k]=(rdp,n1,n2)

matched=[(disc[k][0],k,disc[k][1],rep[k][0],rep[k][1],rep[k][2]) for k in rep]
# keep only events where replication actually measured a change (|rep|>=floor)
tested=[m for m in matched if abs(m[3])>=a.min_rep_dpsi]

if not tested:
    print(f"[{a.label}] {len(matched)} matched, 0 with |rep dPSI|>= {a.min_rep_dpsi}"); raise SystemExit

same=sum(1 for m in tested if np.sign(m[2])==np.sign(m[3]))
tot=len(tested)
p=stats.binomtest(same,tot,0.5,alternative="greater").pvalue
# correlation over ALL matched (not just above floor) — robust
dd=np.array([m[2] for m in matched]); rr=np.array([m[3] for m in matched])
rho,prho=stats.spearmanr(dd,rr)

print("="*60)
print(f"[{a.label}] unique discovery RBM20 events matched: {len(matched)}")
print(f"  tested (|rep dPSI|>={a.min_rep_dpsi}): {tot}")
print(f"  same-direction: {same}/{tot} ({100*same/tot:.0f}%)  binomial p(>50%) = {p:.4g}")
print(f"  effect-size correlation (all matched): rho={rho:.3f}, p={prho:.4g}  (n={len(matched)})")
print("\nper-gene concordance (tested events):")
bygene={}
for g,k,dd_,rr_,n1,n2 in tested:
    bygene.setdefault(g,[0,0]); bygene[g][0]+=int(np.sign(dd_)==np.sign(rr_)); bygene[g][1]+=1
for g in sorted(bygene):
    s,t=bygene[g]; print(f"  {g:8s} {s}/{t} same-direction")
print("="*60)
