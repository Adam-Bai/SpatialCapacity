"""Descriptive QC inspired by spatial-omics graph workflows.
Uses supplied graph; does not infer neighbors or biological interactions."""
import argparse,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"advanced"))
from common import *
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score

def moran(x,u,v):
    x=np.asarray(x,float)
    ok=np.isfinite(x)
    if not ok.all():return np.nan
    z=x-x.mean();den=np.dot(z,z)
    if not len(u) or den==0:return np.nan
    return len(x)*np.dot(z[u],z[v])/(len(u)*den)

def run(c):
    S=c.read("spots","dataset sample spot_id x y reference capacity")
    B=c.read("spatial_edges","dataset sample spot_a spot_b")
    P=c.read("predictions","dataset sample spot_id method seed cluster")
    M=c.read("metrics","dataset sample method seed ARI NMI")
    summary=[];morans=[];comparisons=[]
    if S is None:return
    require_unique(S,["dataset","sample","spot_id"])
    numeric(S,["x","y","capacity"])
    for suffix,g in groups(S):
        ds,s=g.iloc[0][["dataset","sample"]];g=g.reset_index(drop=True)
        ix=pd.Series(g.index,index=g.spot_id)
        counts=g.reference.value_counts();p=counts/counts.sum()
        entropy=float(-(p*np.log(p)).sum()) if len(p) else np.nan
        summary.append(dict(dataset=ds,sample=s,n_spots=len(g),n_labeled=int(counts.sum()),K=len(counts),effective_K=float(np.exp(entropy)) if len(p) else np.nan,largest_fraction=float(p.max()) if len(p) else np.nan))
        if len(counts):
            counts=counts.sort_values()
            f,a=figax(4,max(2,len(counts)*.13));a.barh(counts.index,counts.values,color="#4E79A7");a.set_xlabel("Labeled spots");c.save(f,"class_size_"+suffix)
            f,a=figax();a.plot(np.r_[0,np.arange(1,len(p)+1)/len(p)],np.r_[0,np.cumsum(np.sort(p))],c=color("SpatialCapacity"));a.plot([0,1],[0,1],ls="--",c="#A6ADB4");a.set(xlabel="Fraction of domains",ylabel="Cumulative fraction of spots",xlim=(0,1),ylim=(0,1));c.save(f,"class_lorenz_"+suffix)
        qc=[n for n in ["umi","n_genes","mito_pct","capacity"] if n in g]
        for n in qc:
            x=pd.to_numeric(g[n],errors="coerce").dropna()
            if x.empty:continue
            f,a=figax();a.hist(x,bins=min(40,max(5,int(np.sqrt(len(x))))),color=color("SpatialCapacity"),alpha=.8);a.set(xlabel=n,ylabel="Spots");c.save(f,"qc_distribution_"+n+"_"+suffix)
        if "umi" in g:
            x=pd.to_numeric(g.umi,errors="coerce");valid=(x>0)&np.isfinite(x)
            if valid.any():
                f,a=figax();h=a.hexbin(np.log10(x[valid]),g.loc[valid,"capacity"],gridsize=25,mincnt=1,cmap="viridis");f.colorbar(h,ax=a,label="Spots");a.set(xlabel="log10 UMI",ylabel="Capacity");c.save(f,"qc_umi_capacity_"+suffix)
        if B is not None:
            e=B[(B.dataset==ds)&(B["sample"]==s)].copy()
            if len(e):
                if (~e.spot_a.isin(ix.index)|~e.spot_b.isin(ix.index)).any():raise ValueError("Unknown edge endpoint: "+suffix)
                u=ix.loc[e.spot_a].to_numpy();v=ix.loc[e.spot_b].to_numpy()
                if (u==v).any() or len(set(zip(np.minimum(u,v),np.maximum(u,v))))!=len(u):raise ValueError("Duplicate/self edge: "+suffix)
                degree=np.bincount(np.r_[u,v],minlength=len(g))
                summary[-1].update(n_edges=len(u),isolated_spots=int((degree==0).sum()))
                f,a=figax();a.hist(degree,bins=np.arange(degree.max()+2)-.5,color="#8172B3");a.set(xlabel="Graph degree",ylabel="Spots");c.save(f,"graph_degree_"+suffix)
                f,a=figax();h=a.scatter(g.x,g.y,c=degree,s=5,cmap="viridis",linewidths=0);a.set_aspect("equal");a.invert_yaxis();a.axis("off");f.colorbar(h,ax=a,label="Degree");c.save(f,"graph_degree_map_"+suffix)
                for n in ["capacity","umi","entropy","RNA","Histology","Spatial","conflict"]:
                    if n in g:
                        x=pd.to_numeric(g[n],errors="coerce").to_numpy()
                        # Remove missing nodes and their incident edges; report size.
                        keep=np.isfinite(x);mapping=np.full(len(g),-1,int);mapping[keep]=np.arange(keep.sum());edges=keep[u]&keep[v]
                        val=moran(x[keep],mapping[u[edges]],mapping[v[edges]]) if keep.sum()>1 else np.nan
                        morans.append(dict(dataset=ds,sample=s,feature=n,n_nodes=int(keep.sum()),n_edges=int(edges.sum()),moran_I=val))
                lab=g.reference.to_numpy();valid=pd.notna(lab[u])&pd.notna(lab[v]);a1=lab[u[valid]];a2=lab[v[valid]]
                if valid.any():
                    mat=pd.crosstab(np.r_[a1,a2],np.r_[a2,a1]).reindex(index=counts.index,columns=counts.index,fill_value=0)
                    frac=mat.div(mat.sum(axis=1).replace(0,np.nan),axis=0)
                    f,a=figax(5,4);h=heat(a,frac,"Blues");h.set_clim(0,1);f.colorbar(h,ax=a,label="Neighbor-domain fraction");c.save(f,"graph_domain_mixing_"+suffix)
                    same=pd.Series(np.diag(frac),index=frac.index).dropna().sort_values()
                    f,a=figax(4,max(2,len(same)*.13));a.barh(same.index,same.values,color="#8172B3");a.set(xlabel="Same-domain neighbor fraction",xlim=(0,1));c.save(f,"graph_domain_homophily_"+suffix)
        if P is not None:
            t=P[(P.dataset==ds)&(P["sample"]==s)]
            for (method,seed),z in t.groupby(["method","seed"]):
                if not z.spot_id.isin(ix.index).all():raise ValueError("Unknown prediction ID: "+suffix)
                j=g[g.reference.notna()].merge(z[["spot_id","cluster"]],on="spot_id",how="left",validate="one_to_one")
                if j.empty or j.cluster.isna().any():raise ValueError("Incomplete labeled prediction coverage: "+suffix)
                comparisons.append(dict(dataset=ds,sample=s,method=method,seed=seed,n=len(j),ARI=adjusted_rand_score(j.reference,j.cluster),NMI=normalized_mutual_info_score(j.reference,j.cluster)))
    pd.DataFrame(summary).to_csv(c.output/"slice_qc.csv",index=False)
    if morans:
        m=pd.DataFrame(morans);m.to_csv(c.output/"moran_descriptive.csv",index=False)
        for ds,t in m.groupby("dataset"):
            mat=t.pivot(index="sample",columns="feature",values="moran_I")
            if mat.notna().any().any():
                f,a=figax(4,3);h=heat(a,mat,"RdBu_r",True);f.colorbar(h,ax=a,label="Moran I (descriptive)");c.save(f,"moran_"+safe(ds))
    if comparisons:
        q=pd.DataFrame(comparisons)
        if M is not None:
            r=M[["dataset","sample","method","seed","ARI","NMI"]].copy()
            q=q.merge(r,on=["dataset","sample","method","seed"],how="left",suffixes=("_recomputed","_reported"),validate="one_to_one")
            for metric in ["ARI","NMI"]:q["delta_"+metric]=q[metric+"_recomputed"]-q[metric+"_reported"]
        q.to_csv(c.output/"metric_recheck.csv",index=False)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",type=Path,required=True);p.add_argument("--output",type=Path,required=True);p.add_argument("--formats",default="pdf");p.add_argument("--demo",action="store_true");p.add_argument("--seed",type=int,default=0)
    c=Context(p.parse_args());run(c);c.finish()
