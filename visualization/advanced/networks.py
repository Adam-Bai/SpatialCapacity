"""Visualize supplied communication, gene and multimodal networks; no inference."""
from common import *
from matplotlib.patches import FancyArrowPatch
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

def nodes_for(c,S,g):
    if S is None:raise ValueError("Network maps require spots.csv")
    ds,s=g.iloc[0][["dataset","sample"]]
    t=S[(S.dataset==ds)&(S["sample"]==s)].set_index("spot_id")
    if t.empty:raise ValueError("No matching spatial coordinates")
    return t

def endpoints(t,g,source,target):
    if not (set(g[source])|set(g[target])) <= set(t.index):raise ValueError("Unknown network endpoint")
    return t.loc[g[source],["x","y"]].to_numpy(),t.loc[g[target],["x","y"]].to_numpy()

def top_edges(g,k,score):
    return g.assign(_strength=g[score].abs()).sort_values("_strength",ascending=False,kind="stable").head(k)

def spatial_base(a,t):
    a.scatter(t.x,t.y,s=3,c="#D9D9D9",linewidths=0,rasterized=True)
    a.set_aspect("equal");a.invert_yaxis();a.axis("off")

def draw_network(c,g,source,target,score,name,directed):
    require_unique(g,[source,target]);numeric(g,[score])
    if (g[source]==g[target]).any():raise ValueError("Self edges not supported")
    g=top_edges(g,150,score)
    names=sorted(set(g[source])|set(g[target]));n=len(names)
    if n>100:raise ValueError("Network has >100 displayed nodes; supply a smaller predefined subnetwork")
    theta=np.linspace(0,2*np.pi,n,endpoint=False)
    pos=dict(zip(names,np.c_[np.cos(theta),np.sin(theta)]))
    denom=max(float(g[score].abs().max()),1e-12)
    f,a=figax(6,6)
    for _,r in g.iterrows():
        val=r[score];u,v=pos[r[source]],pos[r[target]]
        col="#B2182B" if val<0 else "#2878B5";lw=.4+2*abs(val)/denom
        a.add_patch(FancyArrowPatch(u,v,arrowstyle="-|>" if directed else "-",mutation_scale=7,connectionstyle="arc3,rad=.12",linewidth=lw,color=col,alpha=.5,shrinkA=4,shrinkB=4))
    regulators=set(g[source]) if directed else set()
    for node,(x,y) in pos.items():
        a.scatter(x,y,s=18,c="#3D9970" if node in regulators else "#8172B3",zorder=3)
        a.text(x*1.13,y*1.13,node,fontsize=5,ha="left" if x>=0 else "right",va="center")
    a.set(xlim=(-1.65,1.65),ylim=(-1.3,1.3),aspect="equal");a.axis("off")
    a.legend(handles=[Line2D([0],[0],color="#2878B5",label="Nonnegative weight"),Line2D([0],[0],color="#B2182B",label="Negative weight")],loc="lower center")
    a.set_title("Supplied network (up to 150 strongest edges)")
    c.save(f,name)

def run(c):
    S=c.read("spots","dataset sample spot_id x y")
    if S is not None:numeric(S,["x","y"]);require_unique(S,["dataset","sample","spot_id"])
    C=c.read("communication_edges","dataset sample sender_spot receiver_spot ligand receptor score")
    if C is not None:
        numeric(C,["score"]);require_unique(C,["dataset","sample","sender_spot","receiver_spot","ligand","receptor"])
        for suffix,g in groups(C):
            t=nodes_for(c,S,g)
            for (lig,rec),z in g.groupby(["ligand","receptor"]):
                if (z.sender_spot==z.receiver_spot).any():raise ValueError("Self communication edges not supported")
                endpoints(t,z,"sender_spot","receiver_spot")
                z=top_edges(z,200,"score")
                u,v=endpoints(t,z,"sender_spot","receiver_spot")
                f,a=figax(4,4);spatial_base(a,t);den=max(z.score.abs().max(),1e-12)
                for p,q,w in zip(u,v,z.score):
                    a.add_patch(FancyArrowPatch(p,q,arrowstyle="-|>",mutation_scale=7,color="#2878B5" if w>=0 else "#B2182B",linewidth=.4+1.8*abs(w)/den,alpha=.65))
                a.set_title(str(lig)+" / "+str(rec)+" (up to 200 edges)")
                c.save(f,"communication_map_"+suffix+"__"+safe(lig)+"__"+safe(rec))
    for name,src,dst,directed in [("coexpression_edges","gene_a","gene_b",False),("regulon_edges","regulator","target",True)]:
        E=c.read(name,f"dataset sample {src} {dst} weight")
        if E is None:continue
        for suffix,g in groups(E):
            g=g.copy()
            if not directed:
                pairs=[sorted((a,b)) for a,b in zip(g[src],g[dst])]
                g[src]=[p[0] for p in pairs];g[dst]=[p[1] for p in pairs]
            draw_network(c,g,src,dst,"weight",name+"_"+suffix,directed)
    W=c.read("wnn_edges","dataset sample spot_a spot_b modality weight")
    if W is not None:
        numeric(W,["weight"])
        if (W.weight<0).any() or (W.spot_a==W.spot_b).any():raise ValueError("Invalid WNN weights/self edges")
        for suffix,g in groups(W):
            t=nodes_for(c,S,g)
            for m,z in g.groupby("modality"):
                pairs=[tuple(sorted((a,b))) for a,b in zip(z.spot_a,z.spot_b)]
                if len(set(pairs))!=len(pairs):raise ValueError("Duplicate undirected WNN edge")
                u,v=endpoints(t,z,"spot_a","spot_b")
                # All supplied edges shown, no learned graph.
                f,a=figax(4,4);spatial_base(a,t)
                w=z.weight.to_numpy();den=max(w.max(),1e-12)
                lc=LineCollection(np.stack([u,v],axis=1),linewidths=.15+1.2*w/den,colors=color(m),alpha=.5,rasterized=True)
                a.add_collection(lc);a.set_title("Supplied WNN edges: "+str(m));c.save(f,"wnn_map_"+suffix+"__"+safe(m))
