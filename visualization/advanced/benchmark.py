"""Extended benchmark, robustness and supplied uncertainty."""
from common import *
def run(ctx):
    M=ctx.read("metrics","dataset sample method seed ARI NMI")
    if M is not None:
        require_unique(M,["dataset","sample","method","seed"])
        S=M.groupby(["dataset","sample","method"],as_index=False).mean(numeric_only=True)
        for metric in ["ARI","NMI","MacroF1","RareF1","BoundaryF1"]:
            if metric not in S:continue
            for ds,g in S.groupby("dataset"):
                p=g.pivot(index="sample",columns="method",values=metric).dropna()
                if p.empty:continue
                r=p.rank(axis=1,ascending=False,method="average").mean().sort_values()
                f,a=figax(4,3);a.barh(r.index,r,color=[color(x) for x in r.index]);a.invert_yaxis();a.set_xlabel("Mean rank (complete paired slices)");ctx.save(f,"rank_"+metric+"__"+safe(ds))
                if "SpatialCapacity" in p and len(p.columns)>1:
                    d=p.drop(columns="SpatialCapacity").rsub(p.SpatialCapacity,axis=0)
                    f,a=figax(5,3);h=heat(a,d,"RdBu_r",True);f.colorbar(h,ax=a,label="SpatialCapacity minus baseline");ctx.save(f,"paired_delta_"+metric+"__"+safe(ds))
        for resource in ["seconds","memory_gb","mean_dim"]:
            if resource not in S:continue
            for ds,g in S.groupby("dataset"):
                t=g.groupby("method")[[resource,"ARI"]].mean().dropna().sort_values([resource,"ARI"],ascending=[True,False])
                if t.empty:continue
                f,a=figax();best=-np.inf;front=[]
                for m,v in t.iterrows():
                    a.scatter(v[resource],v.ARI,color=color(m));a.annotate(m,(v[resource],v.ARI),xytext=(3,3),textcoords="offset points",fontsize=5)
                    if v.ARI>best:front.append((v[resource],v.ARI));best=v.ARI
                if front:a.plot(*np.array(front).T,c="#2878B5",ls="--",lw=.8)
                a.set(xlabel=resource,ylabel="ARI");ctx.save(f,"pareto_"+resource+"__"+safe(ds))
    B=ctx.read("budget","dataset sample arm budget ARI")
    if B is not None:
        numeric(B,["budget","ARI"])
        for ds,g in B.groupby("dataset"):
            s=g.groupby(["sample","arm","budget"],as_index=False).ARI.mean()
            for b,t in s.groupby("budget"):
                p=t.pivot(index="sample",columns="arm",values="ARI").dropna()
                if "Fixed" not in p or "SpatialCapacity" not in p:continue
                f,a=figax()
                for _,r in p.iterrows():a.plot([0,1],[r.Fixed,r.SpatialCapacity],marker="o",ms=3,color="#A6ADB4")
                a.set_xticks([0,1],["Fixed","SpatialCapacity"]);a.set(ylabel="ARI",title="Equal budget: "+str(b));ctx.save(f,"equal_budget_"+safe(ds)+"__"+safe(b))
    R=ctx.read("robustness","dataset sample method perturbation level ARI NMI")
    if R is not None:
        numeric(R,["level","ARI","NMI"])
        for (ds,p),g in R.groupby(["dataset","perturbation"]):
            for metric in ["ARI","NMI"]:
                f,a=figax()
                for m,t in g.groupby("method"):
                    h=t.groupby(["sample","level"])[metric].mean().groupby("level").agg(["mean","std"]);xx=h.index.to_numpy(float);yy=h["mean"].to_numpy(float);sd=h["std"].fillna(0).to_numpy(float)
                    a.plot(xx,yy,label=m,marker="o",ms=3);a.fill_between(xx,yy-sd,yy+sd,alpha=.12)
                a.set(xlabel=str(p),ylabel=metric);a.legend();ctx.save(f,"robustness_"+safe(ds)+"__"+safe(p)+"__"+metric)
    H=ctx.read("sensitivity","dataset sample parameter_x parameter_y ARI")
    if H is not None:
        numeric(H,["parameter_x","parameter_y","ARI"])
        for ds,g in H.groupby("dataset"):
            m=g.groupby(["sample","parameter_x","parameter_y"]).ARI.mean().groupby(["parameter_x","parameter_y"]).mean().unstack()
            f,a=figax(4,3);h=heat(a,m);a.set(xlabel="Parameter y",ylabel="Parameter x");f.colorbar(h,ax=a,label="ARI");ctx.save(f,"sensitivity_"+safe(ds))
    F=ctx.read("effects","dataset contrast unit effect lower upper")
    if F is not None:
        numeric(F,["effect","lower","upper"])
        if ((F.lower>F.effect)|(F.upper<F.effect)).any():raise ValueError("Invalid interval")
        for (ds,c),g in F.groupby(["dataset","contrast"]):
            f,a=figax(4,max(2,len(g)*.22));y=np.arange(len(g));a.errorbar(g.effect,y,xerr=[g.effect-g.lower,g.upper-g.effect],fmt="o",ms=3,color=color("SpatialCapacity"),capsize=2);a.set_yticks(y,g.unit);a.axvline(0,color="#A6ADB4",ls="--");a.set_xlabel("Supplied effect and interval");ctx.save(f,"forest_"+safe(ds)+"__"+safe(c))
    C=ctx.read("class_metrics","dataset sample domain method n recall f1")
    if C is not None:
        numeric(C,["n","recall","f1"]);require_unique(C,["dataset","sample","domain","method"])
        for suffix,g in groups(C):
            for metric in ["recall","f1"]:
                m=g.pivot(index="domain",columns="method",values=metric)
                f,a=figax(4,max(2,len(m)*.14));h=heat(a,m,"viridis");h.set_clim(0,1);f.colorbar(h,ax=a,label=metric);ctx.save(f,"class_"+metric+"_"+suffix)
                if {"SpatialCapacity","Fixed"}<=set(m):
                    delta=m.SpatialCapacity-m.Fixed;n=g[g.method=="SpatialCapacity"].set_index("domain").n.reindex(m.index)
                    f,a=figax();a.scatter(n,delta,c=color("SpatialCapacity"),s=14);a.axhline(0,c="#A6ADB4");a.set(xscale="log",xlabel="Reference domain size",ylabel="Delta "+metric);ctx.save(f,"rare_gain_"+metric+"_"+suffix)
