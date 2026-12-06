"""Molecular plots from explicitly supplied summaries, no inference."""
from common import *
def run(ctx):
    G=ctx.read("gsea_curve","term rank running_score hit")
    if G is not None:
        numeric(G,["rank","running_score","hit"]);require_unique(G,["term","rank"])
        for term,g in G.groupby("term"):
            g=g.sort_values("rank");f,a=plt.subplots(2,1,figsize=(4,2.7),sharex=True,gridspec_kw={"height_ratios":[4,1]},layout="constrained")
            a[0].plot(g["rank"],g.running_score,c="#3D9970");a[0].axhline(0,c="#A6ADB4");a[0].set(ylabel="Running ES",title=str(term));a[1].vlines(g.loc[g.hit==1,"rank"],0,1,lw=.5);a[1].set(yticks=[],xlabel="Rank");ctx.save(f,"gsea_"+safe(term))
    C=ctx.read("composition","dataset sample group category fraction")
    if C is not None:
        numeric(C,["fraction"]);require_unique(C,["dataset","sample","group","category"])
        if not C.fraction.between(0,1).all() or not np.allclose(C.groupby(["dataset","sample","group"]).fraction.sum(),1,atol=.001):raise ValueError("Composition fractions must sum to one per group")
        for suffix,g in groups(C):
            m=g.pivot(index="group",columns="category",values="fraction").fillna(0);f,a=figax(5,3);m.plot.bar(stacked=True,ax=a,color=list(categorical(m.columns).values()),width=.8);a.set(ylabel="Fraction",ylim=(0,1));a.legend(bbox_to_anchor=(1,1),fontsize=5);ctx.save(f,"composition_"+suffix)
    Q=ctx.read("gene_network","term gene weight")
    if Q is not None:
        numeric(Q,["weight"]);require_unique(Q,["term","gene"])
        terms=sorted(Q.term.unique());genes=sorted(Q.gene.unique());tp={v:i for i,v in enumerate(terms)};gp={v:i for i,v in enumerate(genes)}
        f,a=figax(6,max(2,len(genes)*.16));den=max(Q.weight.abs().max(),1e-9)
        for _,r in Q.iterrows():a.plot([0,1],[tp[r.term]/max(len(terms)-1,1),gp[r.gene]/max(len(genes)-1,1)],c="#A6ADB4",lw=.3+abs(r.weight)/den,alpha=.5)
        for vals,x,c in [(terms,0,"#2878B5"),(genes,1,"#3D9970")]:
            for i,v in enumerate(vals):
                y=i/max(len(vals)-1,1);a.scatter(x,y,c=c,s=12);a.text(x+(-.025 if x==0 else .025),y,v,ha="right" if x==0 else "left",va="center",fontsize=6)
        a.set(xlim=(-.5,1.5),ylim=(-.04,1.04));a.axis("off");ctx.save(f,"gene_term_network")
    L=ctx.read("ligand_receptor","dataset sample sender receiver ligand receptor score")
    if L is not None:
        numeric(L,["score"])
        for suffix,g in groups(L):
            g=g.assign(pair=g.ligand.astype(str)+"–"+g.receptor.astype(str),route=g.sender.astype(str)+" → "+g.receiver.astype(str))
            require_unique(g,["pair","route"])
            m=g.pivot(index="pair",columns="route",values="score");f,a=figax(6,max(2,len(m)*.2));h=heat(a,m);f.colorbar(h,ax=a,label="Supplied interaction score");ctx.save(f,"ligand_receptor_"+suffix)
