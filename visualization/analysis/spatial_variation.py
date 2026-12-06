"""Within-slice exploratory Moran I permutation tests on an explicit graph.
The null is exchangeability of expression over the specified nodes, not
population-level replication or causal evidence. No graph learning."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ora import bh

def stat(z,G,den):
    return len(z)*float(z@(G@z))/(float(G.sum())*den)
def run(genes,edges,nperm,seed):
    genes=genes.copy()
    genes["expression"]=pd.to_numeric(genes.expression,errors="raise")
    if genes.duplicated(["spot_id","gene"]).any() or not np.isfinite(genes.expression).all():raise ValueError("Duplicate or invalid gene observations")
    if genes[["spot_id","gene"]].isna().any().any() or edges[["spot_a","spot_b"]].isna().any().any():raise ValueError("Missing identifiers")
    matrix=genes.pivot(index="spot_id",columns="gene",values="expression")
    if matrix.isna().any().any():raise ValueError("Every tested gene must cover every spot, including zeros")
    ix={v:i for i,v in enumerate(matrix.index)}
    if not set(edges.spot_a)<=set(ix) or not set(edges.spot_b)<=set(ix):raise ValueError("Unknown graph endpoint")
    u=edges.spot_a.map(ix).to_numpy(int);v=edges.spot_b.map(ix).to_numpy(int)
    if not len(u) or (u==v).any() or len(set(zip(np.minimum(u,v),np.maximum(u,v))))!=len(u):raise ValueError("Graph must have unique undirected edges and no self loops")
    G=sparse.csr_matrix((np.ones(2*len(u)),(np.r_[u,v],np.r_[v,u])),shape=(len(matrix),len(matrix)))
    if len(matrix)<3:raise ValueError("Need at least three nodes")
    rng=np.random.default_rng(seed);rows=[]
    for gene in matrix.columns:
        z=matrix[gene].to_numpy(float);z=z-z.mean();den=float(z@z)
        if den<=0:rows.append((gene,np.nan,np.nan,"constant"));continue
        obs=stat(z,G,den);ge=0
        for _ in range(nperm):
            q=rng.permutation(z)
            ge+=stat(q,G,den)>=obs-1e-12
        rows.append((gene,obs,(ge+1)/(nperm+1),"tested"))
    out=pd.DataFrame(rows,columns=["gene","moran_I","pvalue","status"]);keep=out.status=="tested"
    out["padj"]=np.nan;out.loc[keep,"padj"]=bh(out.loc[keep,"pvalue"])
    out["n_spots"]=len(matrix);out["n_edges"]=len(u);out["n_isolated"]=int((np.asarray(G.sum(axis=1)).ravel()==0).sum())
    return out.sort_values(["padj","moran_I"],ascending=[True,False],na_position="last")
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    p.add_argument("--permutations",type=int,default=999);p.add_argument("--seed",type=int,default=42)
    p.add_argument("--max-genes",type=int,default=200,help="Explicit safety limit; increase only intentionally")
    p.add_argument("--demo",action="store_true")
    a=p.parse_args()
    if a.input.name.startswith("demo") and not a.demo:raise ValueError("Synthetic input requires --demo")
    if a.permutations<99 or a.max_genes<1:raise ValueError("Require at least 99 permutations and positive gene limit")
    genes=pd.read_csv(a.input/"gene_spatial.csv",dtype=str)
    edges=pd.read_csv(a.input/"spatial_edges.csv",dtype=str)
    if not {"dataset","sample","spot_id","gene","expression"}<=set(genes) or not {"dataset","sample","spot_a","spot_b"}<=set(edges):raise ValueError("Incorrect headers")
    if genes[["dataset","sample"]].isna().any().any() or edges[["dataset","sample"]].isna().any().any():raise ValueError("Missing slice identifiers")
    if genes.gene.nunique()>a.max_genes:raise ValueError("Gene count exceeds explicit limit; select a prespecified panel or increase --max-genes")
    a.output.mkdir(parents=True,exist_ok=True)
    results=[]
    for (ds,s),g in genes.groupby(["dataset","sample"],sort=True):
        e=edges[(edges.dataset==ds)&(edges["sample"]==s)]
        r=run(g,e,a.permutations,a.seed);r.insert(0,"sample",s);r.insert(0,"dataset",ds);results.append(r)
    if not results:raise ValueError("No gene observations")
    out=pd.concat(results,ignore_index=True);out.to_csv(a.output/"spatial_variation.csv",index=False)
    import re
    plt.rcParams.update({"font.size":7,"font.family":"sans-serif","pdf.fonttype":42,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    names=[]
    for (ds,s),g in out[out.status=="tested"].groupby(["dataset","sample"]):
        name="svg_moran_"+re.sub(r"[^a-zA-Z0-9_.-]","_",ds+"__"+s)
        if name in names:raise ValueError("Colliding slice names")
        names.append(name)
        fig,ax=plt.subplots(figsize=(3.5,2.7),layout="constrained")
        ax.scatter(g.moran_I,-np.log10(g.padj.clip(lower=np.finfo(float).tiny)),c="#2878B5",s=12,alpha=.75)
        ax.axhline(-np.log10(.05),ls="--",lw=.65,c="#A6ADB4")
        ax.set(xlabel="Moran's I",ylabel="-log10 BH-adjusted P")
        for _,r in g.nsmallest(min(5,len(g)),"padj").iterrows():ax.annotate(r.gene,(r.moran_I,-np.log10(max(r.padj,np.finfo(float).tiny))),fontsize=5,xytext=(3,3),textcoords="offset points")
        if a.demo:fig.text(.99,.005,"SYNTHETIC DEMO - NOT RESULTS",ha="right",fontsize=5)
        for ext in ["pdf","svg"]:fig.savefig(a.output/(name+"."+ext),bbox_inches="tight")
        plt.close(fig)
    (a.output/"spatial_variation_manifest.json").write_text(json.dumps({"demo":a.demo,"permutations":a.permutations,"seed":a.seed,"null":"within-slice exchangeable node expression; one-sided positive spatial autocorrelation","adjustment":"BH across tested nonconstant genes separately per slice","min_nominal_p":1/(a.permutations+1),"produced":names,"n_rows":len(out)},indent=2))
    print("Spatial variation:",len(out),"gene/slice rows")
if __name__=="__main__":main()
