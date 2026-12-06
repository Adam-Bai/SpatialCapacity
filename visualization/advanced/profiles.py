"""Spatial gradients and molecular profile panels from supplied observations."""
import argparse
from pathlib import Path
from common import *

def run(c):
    S=c.read("spots","dataset sample spot_id x y reference capacity")
    G=c.read("gene_spatial","dataset sample spot_id gene expression")
    T=c.read("spatial_axis","dataset sample axis spot_id distance")
    if S is not None:
        numeric(S,["x","y","capacity"]);require_unique(S,["dataset","sample","spot_id"])
        if G is not None:
            numeric(G,["expression"]);require_unique(G,["dataset","sample","spot_id","gene"])
        if T is not None:
            numeric(T,["distance"]);require_unique(T,["dataset","sample","axis","spot_id"])
        for suffix,g in groups(S):
            ds,s=g.iloc[0][["dataset","sample"]];genes=None
            if G is not None:
                t=G[(G.dataset==ds)&(G["sample"]==s)]
                if len(t):
                    genes=t.pivot(index="spot_id",columns="gene",values="expression").reindex(g.spot_id)
                    if not t.spot_id.isin(g.spot_id).all() or genes.isna().any().any():raise ValueError("Gene table must cover exactly all spots: "+suffix)
                    # Shared geometric limits, individual expression scales explicitly labeled.
                    for start in range(0,len(genes.columns),12):
                        block=genes.iloc[:,start:start+12];n=len(block.columns);cols=min(4,n);rows=int(np.ceil(n/cols))
                        fig,axs=plt.subplots(rows,cols,figsize=(cols*1.7,rows*1.65),squeeze=False,layout="constrained")
                        for ax,gene in zip(axs.ravel(),block.columns):
                            h=ax.scatter(g.x,g.y,c=block[gene].to_numpy(),s=5,cmap="magma",linewidths=0,rasterized=True)
                            ax.set_aspect("equal");ax.invert_yaxis();ax.axis("off");ax.set_title(str(gene));fig.colorbar(h,ax=ax,shrink=.65)
                        for ax in axs.ravel()[n:]:ax.axis("off")
                        c.save(fig,"gene_atlas_"+suffix+"__"+str(start//12+1))
                    # Descriptive means and nonzero fractions, not DE.
                    joined=g.set_index("spot_id")[["reference","capacity"]]
                    j=joined[joined.reference.notna()]
                    if len(j):
                        # Operate on a separate gene matrix so gene names cannot overwrite metadata fields.
                        expr=genes.loc[j.index];ref=j.reference
                        means=expr.groupby(ref).mean()
                        f,a=figax(max(3,min(9,len(means.columns)*.23)),max(2,len(means)*.16))
                        h=heat(a,means,"magma");f.colorbar(h,ax=a,label="Mean supplied expression");c.save(f,"gene_domain_matrix_"+suffix)
                        means.to_csv(c.output/("gene_domain_means_"+suffix+".csv"))
                        # Dot plot only if input values have a meaningful zero; users must supply counts/nonnegative expression.
                        if (expr.to_numpy()>=0).all():
                            frac=(expr>0).groupby(ref).mean().reindex(means.index)
                            x,y=np.meshgrid(np.arange(len(means.columns)),np.arange(len(means)))
                            f,a=figax(max(3,min(9,len(means.columns)*.27)),max(2,len(means)*.17))
                            h=a.scatter(x.ravel(),y.ravel(),s=45*frac.to_numpy().ravel(),c=means.to_numpy().ravel(),cmap="magma",linewidths=0)
                            a.set_xticks(range(len(means.columns)),means.columns,rotation=90);a.set_yticks(range(len(means)),means.index,fontsize=5);a.invert_yaxis()
                            f.colorbar(h,ax=a,label="Mean supplied expression")
                            handles=[a.scatter([],[],s=45*v,c="#A6ADB4",label=f"{v:.0%}") for v in [.25,.5,1]]
                            a.legend(handles=handles,title="Nonzero fraction",bbox_to_anchor=(1,1),loc="lower left",fontsize=5)
                            c.save(f,"gene_domain_dot_"+suffix)
            if T is None:continue
            t=T[(T.dataset==ds)&(T["sample"]==s)]
            for axis,z in t.groupby("axis"):
                if not z.spot_id.isin(g.spot_id).all():raise ValueError("Unknown axis spot")
                if len(z)<3:raise ValueError("Spatial axis needs at least 3 supplied positions")
                j=z[["spot_id","distance"]].merge(g,on="spot_id",validate="one_to_one").sort_values("distance")
                # Axis is predeclared; distance is supplied, not inferred from results.
                f,a=figax();h=a.scatter(g.x,g.y,s=3,c="#D9D9D9",linewidths=0)
                h=a.scatter(j.x,j.y,c=j.distance,s=7,cmap="viridis",linewidths=0);a.set_aspect("equal");a.invert_yaxis();a.axis("off");f.colorbar(h,ax=a,label="Supplied distance");c.save(f,"axis_map_"+suffix+"__"+safe(axis))
                vals=["capacity"]+[k for k in ["RNA","Histology","Spatial","entropy","conflict","umi"] if k in j]
                gene_cols=[]
                if genes is not None:
                    for gene in genes.columns:
                        col="gene:"+str(gene);j[col]=genes.loc[j.spot_id,gene].to_numpy();gene_cols.append(col)
                for block in [vals]+[gene_cols[i:i+6] for i in range(0,len(gene_cols),6)]:
                    if not block:continue
                    fig,axs=plt.subplots(len(block),1,figsize=(4,max(2,len(block)*1.05)),sharex=True,squeeze=False,layout="constrained")
                    for ax,col in zip(axs.ravel(),block):
                        v=pd.to_numeric(j[col],errors="coerce");ok=np.isfinite(v)
                        ax.scatter(j.distance[ok],v[ok],s=5,alpha=.45,c=color("SpatialCapacity"),linewidths=0)
                        bins=pd.cut(j.distance[ok],bins=min(15,max(3,int(np.sqrt(ok.sum())))),duplicates="drop") if ok.sum()>2 and j.distance[ok].nunique()>1 else None
                        if bins is not None:
                            b=pd.DataFrame({"distance":j.distance[ok],"v":v[ok],"bin":bins}).groupby("bin",observed=True).agg(x=("distance","mean"),y=("v","median"))
                            ax.plot(b.x,b.y,color="#30343B",lw=1)
                        ax.set_ylabel(col,fontsize=6)
                    axs[-1,0].set_xlabel("Supplied distance (document units)")
                    c.save(fig,"axis_profile_"+suffix+"__"+safe(axis)+"__"+safe(block[0]))
    A=c.read("expression_distribution","dataset sample domain gene unit expression")
    if A is not None:
        numeric(A,["expression"]);require_unique(A,["dataset","sample","domain","gene","unit"])
        for suffix,g in groups(A):
            domains=sorted(g.domain.unique());p=categorical(domains)
            genes=sorted(g.gene.unique())
            for start in range(0,len(genes),8):
                block=genes[start:start+8]
                f,axs=plt.subplots(len(block),1,figsize=(max(4,min(12,len(domains)*.24)),max(2,len(block)*.95)),sharex=True,squeeze=False,layout="constrained")
                for a,gene in zip(axs.ravel(),block):
                    t=g[g.gene==gene]
                    for i,d in enumerate(domains):
                        v=t.loc[t.domain==d,"expression"].to_numpy()
                        if len(v)>1 and np.ptp(v)>0:
                            vp=a.violinplot(v,positions=[i],widths=.8,showextrema=False,showmedians=True)
                            for b in vp["bodies"]:b.set_facecolor(p[d]);b.set_alpha(.75)
                            vp["cmedians"].set_color("#30343B")
                        elif len(v):a.scatter(i,v[0],c=p[d],s=6)
                    a.set_ylabel(str(gene),fontsize=6)
                axs[-1,0].set_xticks(range(len(domains)),domains,rotation=90,fontsize=5)
                c.save(f,"stacked_expression_violin_"+suffix+"__"+str(start//8+1))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",required=True,type=Path);p.add_argument("--output",required=True,type=Path);p.add_argument("--formats",default="pdf");p.add_argument("--demo",action="store_true");p.add_argument("--seed",type=int,default=0)
    c=Context(p.parse_args());run(c);c.finish()
