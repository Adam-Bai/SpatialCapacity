"""Registered image, gene maps, and graph-boundary comparisons."""
from common import *
from PIL import Image
from matplotlib.collections import LineCollection
from scipy.optimize import linear_sum_assignment

def aligned(ref,pred):
    t=pd.crosstab(ref,pred);i,j=linear_sum_assignment(-t.to_numpy())
    mapping={t.columns[b]:t.index[a] for a,b in zip(i,j)}
    return pred.map(lambda x:mapping.get(x,"unmatched:"+str(x)))
def spatial_ax(ax,g):
    ax.set_aspect("equal");ax.set_xlim(g.x.min(),g.x.max());ax.set_ylim(g.y.max(),g.y.min());ax.axis("off")
def draw_image(ax,im):
    ax.imshow(im,origin="upper",extent=(-.5,im.shape[1]-.5,im.shape[0]-.5,-.5))
    ax.axis("off")
def run(ctx):
    S=ctx.read("spots","dataset sample spot_id x y reference capacity")
    if S is None:return
    numeric(S,["x","y"]);require_unique(S,["dataset","sample","spot_id"])
    palettes={d:categorical(g.reference.dropna()) for d,g in S.groupby("dataset")}
    # Reuse exact v0.1 label colors if this is a full pipeline run.
    for d in palettes:
        p=ctx.output.parent/"python"/("palette_"+safe(d)+".json")
        if p.exists():palettes[d]=json.loads(p.read_text())
    P=ctx.read("predictions","dataset sample spot_id method seed cluster")
    I=ctx.read("images","dataset sample image_path")
    Z=ctx.read("rois","dataset sample roi xmin xmax ymin ymax")
    E=ctx.read("gene_spatial","dataset sample spot_id gene expression")
    B=ctx.read("spatial_edges","dataset sample spot_a spot_b")
    N=ctx.read("neighborhood","dataset sample domain_a domain_b zscore")
    if I is not None: require_unique(I,["dataset","sample"])
    if Z is not None:numeric(Z,["xmin","xmax","ymin","ymax"]);require_unique(Z,["dataset","sample","roi"])
    if E is not None:numeric(E,["expression"]);require_unique(E,["dataset","sample","spot_id","gene"])
    if N is not None:numeric(N,["zscore"]);require_unique(N,["dataset","sample","domain_a","domain_b"])
    for suffix,g in groups(S):
        ds,s=g.iloc[0][["dataset","sample"]]; pal=palettes[ds]; im=None
        if I is not None:
            q=I[(I.dataset==ds)&(I["sample"]==s)]
            if len(q):
                p=(ctx.input/str(q.iloc[0].image_path)).resolve()
                if not p.is_relative_to(ctx.input): raise ValueError("Image must be inside input directory")
                with Image.open(p) as src: im=np.asarray(src.convert("RGB"))
                if (g.x.min()<-.5 or g.y.min()<-.5 or g.x.max()>im.shape[1]-.5 or g.y.max()>im.shape[0]-.5):raise ValueError("Coordinates outside registered image")
                f,a=plt.subplots(1,2,figsize=(6,3),layout="constrained")
                for ax in a:draw_image(ax,im)
                a[0].set_title("H&E");a[1].scatter(g.x,g.y,c=g.reference.map(pal).fillna("#D9D9D9"),s=5,alpha=.75,linewidths=0);a[1].set_title("Reference overlay")
                ctx.save(f,"he_reference_"+suffix)
        q=None
        if P is not None:
            t=P[(P.dataset==ds)&(P["sample"]==s)&(P.seed==ctx.seed)&(P.method=="SpatialCapacity")]
            if len(t):
                q=g[g.reference.notna()].merge(t[["spot_id","cluster"]],on="spot_id",how="left",validate="one_to_one")
                if q.cluster.isna().any():raise ValueError("Missing predictions for labeled spots")
                q["aligned"]=aligned(q.reference,q.cluster)
                if im is not None:
                    f,a=plt.subplots(1,2,figsize=(6,3),layout="constrained")
                    for ax,col,title in zip(a,["reference","aligned"],["Reference","SpatialCapacity"]):
                        draw_image(ax,im);ax.scatter(q.x,q.y,c=q[col].map(pal).fillna("#D9D9D9"),s=5,alpha=.75,linewidths=0);ax.set_title(title)
                    ctx.save(f,"he_prediction_"+suffix)
        if Z is not None:
            for _,z in Z[(Z.dataset==ds)&(Z["sample"]==s)].iterrows():
                if z.xmin>=z.xmax or z.ymin>=z.ymax:raise ValueError("Invalid ROI bounds")
                f,a=plt.subplots(1,2,figsize=(6,3),layout="constrained")
                t=q if q is not None else g
                for ax,col in zip(a,["reference","aligned" if q is not None else "capacity"]):
                    if im is not None:draw_image(ax,im)
                    if col=="capacity":h=ax.scatter(t.x,t.y,c=t.capacity,s=8,cmap="viridis");f.colorbar(h,ax=ax,label="Capacity")
                    else:ax.scatter(t.x,t.y,c=t[col].map(pal).fillna("#D9D9D9"),s=8,linewidths=0)
                    ax.set(xlim=(z.xmin,z.xmax),ylim=(z.ymax,z.ymin),aspect="equal",title=col);ax.axis("off")
                ctx.save(f,"roi_"+suffix+"__"+safe(z.roi))
        if E is not None:
            for gene,t in E[(E.dataset==ds)&(E["sample"]==s)].groupby("gene"):
                j=g.merge(t[["spot_id","expression"]],on="spot_id",how="inner",validate="one_to_one")
                if len(j)!=len(g):raise ValueError("Gene spatial table must cover all spots per gene")
                f,a=figax();h=a.scatter(j.x,j.y,c=j.expression,s=6,cmap="magma",linewidths=0);spatial_ax(a,g);a.set_title(str(gene));f.colorbar(h,ax=a,label="Supplied expression");ctx.save(f,"gene_map_"+suffix+"__"+safe(gene))
        if B is not None and q is not None:
            t=B[(B.dataset==ds)&(B["sample"]==s)].copy()
            if len(t):
                if (t.spot_a==t.spot_b).any():raise ValueError("Self edges")
                t["key"]=[tuple(sorted((a,b))) for a,b in zip(t.spot_a,t.spot_b)]
                require_unique(t,["key"])
                nodes=q.set_index("spot_id")
                t=t[t.spot_a.isin(nodes.index)&t.spot_b.isin(nodes.index)]
                if t.empty:continue
                a=nodes.loc[t.spot_a];b=nodes.loc[t.spot_b]
                ref=a.reference.to_numpy()!=b.reference.to_numpy();pred=a.cluster.to_numpy()!=b.cluster.to_numpy()
                seg=np.stack([a[["x","y"]].to_numpy(),b[["x","y"]].to_numpy()],axis=1)
                f,ax=figax();ax.scatter(g.x,g.y,s=2,c="#D9D9D9",linewidths=0)
                for mask,c,label in [(ref&pred,"#3D9970","Both"),(ref&~pred,"#D55E00","Missed"),(~ref&pred,"#8172B3","Extra")]:
                    ax.add_collection(LineCollection(seg[mask],colors=c,linewidths=.8,label=label))
                spatial_ax(ax,g);ax.legend(loc="upper left",bbox_to_anchor=(1,1));ctx.save(f,"graph_boundary_"+suffix)
                tp=int((ref&pred).sum());fp=int((~ref&pred).sum());fn=int((ref&~pred).sum())
                pd.DataFrame([dict(dataset=ds,sample=s,tp=tp,fp=fp,fn=fn,edge_f1=2*tp/(2*tp+fp+fn) if 2*tp+fp+fn else np.nan)]).to_csv(ctx.output/("graph_boundary_"+suffix+".csv"),index=False)
        if N is not None:
            t=N[(N.dataset==ds)&(N["sample"]==s)]
            if len(t):
                m=t.pivot(index="domain_a",columns="domain_b",values="zscore");f,a=figax(5,4);h=heat(a,m,"RdBu_r",True);f.colorbar(h,ax=a,label="Supplied enrichment z-score");ctx.save(f,"neighborhood_"+suffix)
