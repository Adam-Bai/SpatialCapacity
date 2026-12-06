"""Offline one-sided over-representation analysis with explicit tested universe and GMT.
No external gene-ID mapping, no automatic database downloads."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

def bh(p):
    p=np.asarray(p,float)
    if not len(p):return p
    ix=np.argsort(p);r=p[ix]*len(p)/np.arange(1,len(p)+1)
    q=np.empty(len(p));q[ix]=np.minimum(1,np.minimum.accumulate(r[::-1])[::-1]);return q

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--de",type=Path,required=True);p.add_argument("--universe",type=Path,required=True)
    p.add_argument("--gmt",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    p.add_argument("--direction",choices=["up","down"],required=True);p.add_argument("--fdr",type=float,default=.05);p.add_argument("--lfc",type=float,default=1)
    p.add_argument("--min-size",type=int,default=10);p.add_argument("--max-size",type=int,default=500)
    a=p.parse_args()
    if not 0<a.fdr<=1 or a.lfc<0 or not 1<=a.min_size<=a.max_size:raise ValueError("Invalid thresholds")
    d=pd.read_csv(a.de,dtype={"gene":str});u=pd.read_csv(a.universe,dtype={"gene":str})
    if d.gene.isna().any() or u.gene.isna().any() or d.gene.duplicated().any() or u.gene.duplicated().any():raise ValueError("Invalid gene IDs")
    U=set(u.gene)
    if set(d.gene)!=U:raise ValueError("DE table must match the exact tested universe")
    for col in ["padj","log2FC"]:
        d[col]=pd.to_numeric(d[col],errors="raise")
        if not np.isfinite(d[col]).all():raise ValueError("Invalid "+col)
    if not d.padj.between(0,1).all():raise ValueError("Invalid FDR")
    sel=(d.padj<=a.fdr)&((d.log2FC>=a.lfc) if a.direction=="up" else (d.log2FC<=-a.lfc))
    Q=set(d.loc[sel,"gene"])
    if not Q:raise ValueError("No qualifying query genes; no enrichment result")
    sets={}
    for line in a.gmt.read_text(encoding="utf-8").splitlines():
        if not line.strip():continue
        fields=line.rstrip().split("\t")
        if len(fields)<3 or fields[0] in sets:raise ValueError("Invalid GMT term")
        sets[fields[0]]=set(fields[2:])&U
    rows=[]
    for term,genes in sets.items():
        if not a.min_size<=len(genes)<=a.max_size:continue
        hits=sorted(Q&genes);k=len(hits);pv=float(hypergeom.sf(k-1,len(U),len(genes),len(Q)))
        rows.append((term,k/len(Q),k,pv,len(genes),len(Q),len(U),";".join(hits)))
    if not rows:raise ValueError("No eligible GMT sets: check identifier namespace/species")
    out=pd.DataFrame(rows,columns=["term","gene_ratio","count","pvalue","set_size","query_size","universe_size","hits"])
    out["padj"]=bh(out.pvalue);out=out.sort_values(["padj","pvalue","term"])
    a.output.mkdir(parents=True,exist_ok=True)
    out.to_csv(a.output/"ora_all_tested.csv",index=False)
    # Include only overlapping terms in plotting input; BH was applied to all eligible terms.
    plotted=out[out["count"]>0]
    path=a.output/"enrichment.csv"
    if len(plotted):plotted.to_csv(path,index=False)
    elif path.exists():raise FileExistsError("Stale enrichment.csv; use fresh output directory")
    (a.output/"ora_manifest.json").write_text(json.dumps({"direction":a.direction,"de":str(a.de),"universe":str(a.universe),"gmt":str(a.gmt),"query_fdr":a.fdr,"query_lfc":a.lfc,"n_query":len(Q),"n_universe":len(U),"n_tests":len(out),"n_overlap_terms":len(plotted),"n_significant":int((out.padj<=.05).sum()),"adjustment":"BH across all eligible terms in this direction; up/down separate"},indent=2))
    print("ORA:",len(out),"tested terms;",len(plotted),"overlapping")
if __name__=="__main__":main()
