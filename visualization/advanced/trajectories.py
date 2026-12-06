"""Display supplied pseudotime, trajectory paths, and velocity vectors."""
from common import *
from matplotlib.collections import LineCollection

def map_ax(a,space):
    a.set_aspect("equal");a.axis("off")
    if space=="spatial":a.invert_yaxis()

def run(c):
    P=c.read("pseudotime","dataset sample spot_id lineage pseudotime")
    S=c.read("spots","dataset sample spot_id x y")
    E=c.read("embedding","dataset sample spot_id UMAP1 UMAP2")
    if S is not None:numeric(S,["x","y"]);require_unique(S,["dataset","sample","spot_id"])
    if E is not None:numeric(E,["UMAP1","UMAP2"]);require_unique(E,["dataset","sample","spot_id"])
    if P is not None:
        numeric(P,["pseudotime"]);require_unique(P,["dataset","sample","spot_id","lineage"])
        for suffix,g in groups(P):
            ds,s=g.iloc[0][["dataset","sample"]]
            for lineage,z in g.groupby("lineage"):
                for space,table,cols in [("spatial",S,["x","y"]),("embedding",E,["UMAP1","UMAP2"])]:
                    if table is None:continue
                    t=table[(table.dataset==ds)&(table["sample"]==s)]
                    if not z.spot_id.isin(t.spot_id).all():raise ValueError("Unknown pseudotime spot")
                    j=t.merge(z[["spot_id","pseudotime"]],on="spot_id",how="left",validate="one_to_one")
                    f,a=figax();a.scatter(j[cols[0]],j[cols[1]],s=4,c="#D9D9D9",linewidths=0)
                    ok=j.pseudotime.notna()
                    h=a.scatter(j.loc[ok,cols[0]],j.loc[ok,cols[1]],c=j.loc[ok,"pseudotime"],s=7,cmap="viridis",linewidths=0)
                    map_ax(a,space);f.colorbar(h,ax=a,label="Supplied pseudotime");a.set_title(str(lineage))
                    c.save(f,"pseudotime_"+space+"_"+suffix+"__"+safe(lineage))
    T=c.read("trajectory_nodes","dataset sample space node x y")
    B=c.read("trajectory_edges","dataset sample space node_a node_b")
    if (T is None)!=(B is None):raise ValueError("Trajectory nodes and edges must be supplied together")
    if T is not None:
        numeric(T,["x","y"]);require_unique(T,["dataset","sample","space","node"])
        require_unique(B,["dataset","sample","space","node_a","node_b"])
        for (ds,s,space),g in T.groupby(["dataset","sample","space"]):
            if space not in {"spatial","embedding"}:raise ValueError("space must be spatial or embedding")
            t=g.set_index("node")
            b=B[(B.dataset==ds)&(B["sample"]==s)&(B.space==space)]
            if not (set(b.node_a)|set(b.node_b))<=set(t.index) or (b.node_a==b.node_b).any():raise ValueError("Invalid trajectory endpoints")
            f,a=figax()
            base=S if space=="spatial" else E
            cols=["x","y"] if space=="spatial" else ["UMAP1","UMAP2"]
            if base is not None:
                q=base[(base.dataset==ds)&(base["sample"]==s)]
                a.scatter(q[cols[0]],q[cols[1]],s=4,c="#D9D9D9",linewidths=0)
            if len(b):
                u=t.loc[b.node_a,["x","y"]].to_numpy();v=t.loc[b.node_b,["x","y"]].to_numpy()
                a.add_collection(LineCollection(np.stack([u,v],axis=1),colors="#2878B5",linewidths=1.4))
            a.scatter(t.x,t.y,s=13,c="#E07A5F",zorder=3);map_ax(a,space)
            c.save(f,"trajectory_"+safe(ds)+"__"+safe(s)+"__"+safe(space))
    V=c.read("velocity","dataset sample space spot_id x y vx vy")
    if V is not None:
        numeric(V,["x","y","vx","vy"]);require_unique(V,["dataset","sample","space","spot_id"])
        for (ds,s,space),g in V.groupby(["dataset","sample","space"]):
            if space not in {"spatial","embedding"}:raise ValueError("Invalid velocity space")
            f,a=figax(4,4)
            a.scatter(g.x,g.y,s=4,c="#D9D9D9",linewidths=0,rasterized=True)
            # Vectors in supplied coordinate units, not an inferred streamline.
            q=a.quiver(g.x,g.y,g.vx,g.vy,np.hypot(g.vx,g.vy),angles="xy",scale_units="xy",scale=1,cmap="viridis",width=.003)
            map_ax(a,space);f.colorbar(q,ax=a,label="Supplied vector magnitude")
            c.save(f,"velocity_"+safe(ds)+"__"+safe(s)+"__"+safe(space))

    F=c.read("velocity_grid","dataset sample space x y vx vy")
    if F is not None:
        numeric(F,["x","y","vx","vy"]);require_unique(F,["dataset","sample","space","x","y"])
        for (ds,s,space),g in F.groupby(["dataset","sample","space"]):
            if space not in {"spatial","embedding"}:raise ValueError("Invalid grid space")
            x=np.sort(g.x.unique());y=np.sort(g.y.unique())
            if len(x)<2 or len(y)<2 or len(g)!=len(x)*len(y):raise ValueError("Velocity grid must be complete and rectangular")
            if not np.allclose(np.diff(x),np.diff(x)[0]) or not np.allclose(np.diff(y),np.diff(y)[0]):raise ValueError("Velocity grid must be uniformly spaced")
            u=g.pivot(index="y",columns="x",values="vx").reindex(index=y,columns=x).to_numpy()
            v=g.pivot(index="y",columns="x",values="vy").reindex(index=y,columns=x).to_numpy()
            f,a=figax(4,4);speed=np.hypot(u,v)
            h=a.streamplot(x,y,u,v,color=speed,cmap="viridis",density=1.1,linewidth=.8,arrowsize=.7)
            a.set(xlim=(x[0],x[-1]),ylim=(y[0],y[-1]));map_ax(a,space)
            f.colorbar(h.lines,ax=a,label="Supplied grid vector magnitude")
            c.save(f,"velocity_stream_"+safe(ds)+"__"+safe(s)+"__"+safe(space))
