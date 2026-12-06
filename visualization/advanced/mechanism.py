"""Capacity mechanisms, optimization, and pair corrections."""
from common import *
def run(ctx):
    S=ctx.read("spots","dataset sample spot_id x y reference capacity")
    if S is not None:
        for suffix,g in groups(S):
            numeric(g,["x","y","capacity"])
            # 3D rendering represents spot capacity, not physical tissue height.
            f=plt.figure(figsize=(4,3),layout="constrained");a=f.add_subplot(projection="3d")
            h=a.scatter(g.x,-g.y,g.capacity,c=g.capacity,cmap="viridis",s=5,linewidths=0);a.set(xlabel="x",ylabel="-y",zlabel="Capacity");f.colorbar(h,ax=a,shrink=.6);ctx.save(f,"capacity_landscape_"+suffix)
            if {"RNA","Histology","Spatial"}<=set(g):
                w=g[["RNA","Histology","Spatial"]].apply(pd.to_numeric,errors="raise").to_numpy(float)
                if np.isfinite(w).all() and (w>=0).all() and (w.sum(1)>0).all():
                    w=w/w.sum(1)[:,None];xy=w@np.array([[.5,np.sqrt(3)/2],[0,0],[1,0]])
                    f,a=figax();a.plot([0,.5,1,0],[0,np.sqrt(3)/2,0,0],color="#30343B",lw=.7)
                    h=a.scatter(xy[:,0],xy[:,1],c=g.capacity,s=6,cmap="viridis",alpha=.7,linewidths=0)
                    a.text(.5,.9,"RNA",ha="center");a.text(0,-.04,"Histology",ha="center");a.text(1,-.04,"Spatial",ha="center");a.set_aspect("equal");a.axis("off");f.colorbar(h,ax=a,label="Capacity");ctx.save(f,"evidence_ternary_"+suffix)
                else:ctx.skipped.append("ternary "+suffix+": evidence must be finite nonnegative and nonzero")
            if "conflict" in g:
                numeric(g,["conflict"]);f,a=figax();h=a.scatter(g.x,g.y,c=g.conflict,cmap="magma",s=5,linewidths=0);a.set_aspect("equal");a.invert_yaxis();a.axis("off");f.colorbar(h,ax=a,label="Supplied evidence conflict");ctx.save(f,"conflict_map_"+suffix)
    T=ctx.read("capacity_trace","dataset sample step component capacity")
    if T is not None:
        numeric(T,["step","capacity"]);require_unique(T,["dataset","sample","step","component"])
        for suffix,g in groups(T):
            f,a=figax(4,3)
            for name,t in g.groupby("component"):
                t=t.sort_values("step");a.plot(t.step,t.capacity,marker="o",ms=2,label=str(name))
            a.set(xlabel="Step",ylabel="Allocated capacity");a.legend(ncol=2,fontsize=5);ctx.save(f,"capacity_trace_"+suffix)
            m=g.pivot(index="component",columns="step",values="capacity")
            f,a=figax(4,3);h=heat(a,m);f.colorbar(h,ax=a,label="Capacity");ctx.save(f,"capacity_step_matrix_"+suffix)
            if not m.isna().any().any():
                f,a=figax(4,3);a.stackplot(m.columns.astype(float),m.to_numpy(),labels=m.index,colors=list(categorical(m.index).values()));a.set(xlabel="Step",ylabel="Total allocated capacity");a.legend(fontsize=5,ncol=2);ctx.save(f,"capacity_allocation_"+suffix)
    D=ctx.read("dimension_support","dataset sample component coordinate active")
    if D is not None:
        numeric(D,["active"]);require_unique(D,["dataset","sample","component","coordinate"])
        if not D.active.between(0,1).all():raise ValueError("active must be in [0,1]")
        for suffix,g in groups(D):
            m=g.pivot(index="component",columns="coordinate",values="active")
            f,a=figax(6,4);h=a.imshow(m,aspect="auto",cmap="Blues",vmin=0,vmax=1);a.set_yticks(range(len(m)),m.index,fontsize=5);a.set(xlabel="Latent coordinate",ylabel="Component");f.colorbar(h,ax=a,label="Support weight");ctx.save(f,"support_matrix_"+suffix)
    P=ctx.read("pair_audit","dataset sample step GoodMerge GoodSplit BadMerge BadSplit")
    if P is not None:
        cols=["GoodMerge","GoodSplit","BadMerge","BadSplit"];numeric(P,["step"]+cols);require_unique(P,["dataset","sample","step"])
        if (P[cols]<0).any().any():raise ValueError("Pair counts must be nonnegative")
        for suffix,g in groups(P):
            g=g.sort_values("step");f,a=figax(4,3);pos=np.zeros(len(g));neg=pos.copy()
            for col,c in zip(cols,["#3D9970","#56B4E9","#D55E00","#CC79A7"]):
                v=g[col].to_numpy();good=col.startswith("Good");a.bar(g.step,v if good else -v,bottom=pos if good else neg,color=c,label=col,width=.7)
                if good:pos+=v
                else:neg-=v
            a.axhline(0,color="#30343B",lw=.6);a.set(xlabel="Step",ylabel="Corrected / damaged pairs");a.legend(ncol=2);ctx.save(f,"pair_decomposition_"+suffix)
            f,a=figax();a.plot(g.step,pos+neg,marker="o",c=color("SpatialCapacity"));a.axhline(0,color="#A6ADB4",lw=.7);a.set(xlabel="Step",ylabel="Net corrected pairs");ctx.save(f,"net_pairs_"+suffix)
    O=ctx.read("optimization","dataset sample method step objective")
    if O is not None:
        numeric(O,["step","objective"]);require_unique(O,["dataset","sample","method","step"])
        for suffix,g in groups(O):
            f,a=figax()
            for name,t in g.groupby("method"):
                t=t.sort_values("step");a.plot(t.step,t.objective,label=name)
            a.set(xlabel="Iteration",ylabel="Supplied objective");a.legend();ctx.save(f,"optimization_"+suffix)
    Y=ctx.read("theory","dataset sample observed predicted")
    if Y is not None:
        numeric(Y,["observed","predicted"])
        for ds,g in Y.groupby("dataset"):
            f,a=figax();a.scatter(g.predicted,g.observed,s=12,c=color("SpatialCapacity"),alpha=.7)
            lo=min(g.predicted.min(),g.observed.min());hi=max(g.predicted.max(),g.observed.max());a.plot([lo,hi],[lo,hi],ls="--",c="#A6ADB4");a.set(xlabel="Theory prediction",ylabel="Observation");ctx.save(f,"theory_fit_"+safe(ds))
            f,a=figax();a.scatter(g.predicted,g.observed-g.predicted,s=12,c=color("SpatialCapacity"));a.axhline(0,c="#A6ADB4",ls="--");a.set(xlabel="Theory prediction",ylabel="Residual");ctx.save(f,"theory_residual_"+safe(ds))
