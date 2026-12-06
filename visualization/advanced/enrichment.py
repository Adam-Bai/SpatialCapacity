"""Pathway score ridges and supplied ontology trees (not ontology inference)."""
from common import *
from scipy.stats import gaussian_kde
from matplotlib.colors import Normalize

def run(c):
    D=c.read("pathway_scores","term unit score")
    if D is not None:
        numeric(D,["score"]);require_unique(D,["term","unit"])
        terms=list(D.groupby("term").score.median().sort_values().index)
        lo,hi=D.score.min(),D.score.max();pad=max((hi-lo)*.08,.05);grid=np.linspace(lo-pad,hi+pad,250)
        for start in range(0,len(terms),20):
            block=terms[start:start+20];f,a=figax(5,max(2.5,len(block)*.35))
            for i,t in enumerate(block):
                v=D.loc[D.term==t,"score"].to_numpy(float)
                if len(v)>1 and np.ptp(v)>0:
                    density=gaussian_kde(v)(grid);density=density/max(density.max(),1e-12)*.83
                    a.fill_between(grid,i,i+density,color="#2878B5",alpha=.6);a.plot(grid,i+density,c="#17466A",lw=.55)
                else:a.plot([v[0],v[0]],[i,i+.8],c="#2878B5")
                a.scatter(np.median(v),i,s=9,c="#30343B")
            a.set_yticks(range(len(block)),block);a.set(xlabel="Supplied pathway score",xlim=(grid[0],grid[-1]));a.set_title("Within-pathway scaled densities")
            c.save(f,"pathway_ridges__"+str(start//20+1))
    T=c.read("enrichment_tree","analysis parent child score")
    if T is not None:
        numeric(T,["score"]);require_unique(T,["analysis","child"])
        for analysis,g in T.groupby("analysis"):
            if (g.parent==g.child).any():raise ValueError("Self edge in ontology tree")
            children={}
            for p,ch in zip(g.parent,g.child):children.setdefault(p,[]).append(ch)
            roots=sorted(set(g.parent)-set(g.child))
            if len(roots)!=1:raise ValueError("Supply a rooted tree (single parent per child); ontology DAGs must be reduced explicitly")
            visited=set();pos={};leaf=0
            def walk(node,depth):
                nonlocal leaf
                if node in visited:raise ValueError("Cycle or repeated node")
                visited.add(node)
                if node in children:
                    y=float(np.mean([walk(ch,depth+1) for ch in sorted(children[node])]))
                else:y=leaf;leaf+=1
                pos[node]=(depth,y);return y
            if len(set(g.parent)|set(g.child))>120:raise ValueError("Tree exceeds 120 nodes; supply a smaller term subset")
            walk(roots[0],0)
            if visited!=set(g.parent)|set(g.child):raise ValueError("Disconnected cycle")
            f,a=figax(7,max(3,leaf*.27));scores=g.set_index("child").score
            norm=Normalize(float(scores.min()),float(scores.max()) if scores.max()>scores.min() else float(scores.min())+1)
            for p,ch in zip(g.parent,g.child):
                x,y=pos[p];xx,yy=pos[ch];a.plot([x,x,xx],[y,yy,yy],c="#A6ADB4",lw=.7)
            for k,(x,y) in pos.items():
                a.scatter(x,y,s=20,c=[plt.cm.viridis(norm(scores[k]))] if k in scores else ["#30343B"],zorder=3)
                a.annotate(k,(x,y),xytext=(3,3),textcoords="offset points",fontsize=5)
            a.set_ylim(-.7,max(leaf-.2,.7));a.set_xlim(-.3,max(x for x,y in pos.values())+2);a.axis("off")
            f.colorbar(plt.cm.ScalarMappable(norm=norm,cmap="viridis"),ax=a,label="Supplied term score",shrink=.65)
            c.save(f,"enrichment_tree_"+safe(analysis))
