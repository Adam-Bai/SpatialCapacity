"""Display deconvolution, registered serial sections, and supplied polygon contours."""
from common import *
from matplotlib.collections import PatchCollection
from matplotlib.patches import Wedge,Patch

def run(c):
    D=c.read("deconvolution","dataset sample spot_id cell_type fraction radius")
    if D is not None:
        S=c.read("spots","dataset sample spot_id x y")
        if S is None:raise ValueError("Deconvolution requires spots.csv")
        numeric(S,["x","y"]);require_unique(S,["dataset","sample","spot_id"])
        numeric(D,["fraction","radius"]);require_unique(D,["dataset","sample","spot_id","cell_type"])
        if not D.fraction.between(0,1).all() or (D.radius<=0).any():raise ValueError("Invalid fraction or radius")
        if not np.allclose(D.groupby(["dataset","sample","spot_id"]).fraction.sum(),1,atol=1e-5,rtol=0):raise ValueError("Fractions must sum to one")
        if (D.groupby(["dataset","sample","spot_id"]).radius.nunique()!=1).any():raise ValueError("One pie radius per spot")
        for suffix,g in groups(D):
            ds,s=g.iloc[0][["dataset","sample"]]
            t=S[(S.dataset==ds)&(S["sample"]==s)].set_index("spot_id")
            if not set(g.spot_id)<=set(t.index):raise ValueError("Unknown deconvolution spot")
            m=g.pivot(index="spot_id",columns="cell_type",values="fraction").fillna(0)
            t=t.loc[m.index];r=g.groupby("spot_id").radius.first().reindex(m.index)
            pal=categorical(D.loc[D.dataset==ds,'cell_type']);patches=[];colors=[]
            if len(m)*len(m.columns)>150000:raise ValueError("Too many pie sectors; supply a defined ROI or smaller cell-type panel")
            for i,(sid,row) in enumerate(m.iterrows()):
                theta=0
                for k,val in row.items():
                    if val>0:
                        patches.append(Wedge((t.loc[sid,"x"],t.loc[sid,"y"]),float(r.loc[sid]),theta,theta+360*val));colors.append(pal[k])
                    theta+=360*val
            f,a=figax(5,4);a.add_collection(PatchCollection(patches,facecolors=colors,edgecolors="none",rasterized=True))
            a.autoscale_view();a.set_aspect("equal");a.invert_yaxis();a.axis("off")
            a.legend(handles=[Patch(facecolor=pal[k],label=k) for k in m.columns],bbox_to_anchor=(1,1),loc="upper left",ncol=1 if len(pal)<16 else 2)
            c.save(f,"deconvolution_pies_"+suffix)
            f,a=figax(4,4);dom=m.idxmax(axis=1)
            a.scatter(t.x,t.y,c=dom.map(pal),s=6,linewidths=0,rasterized=True);a.set_aspect("equal");a.invert_yaxis();a.axis("off")
            a.legend(handles=[Patch(facecolor=pal[k],label=k) for k in m.columns],bbox_to_anchor=(1,1),loc="upper left")
            a.set_title("Largest supplied fraction");c.save(f,"deconvolution_dominant_"+suffix)
            for start in range(0,len(m.columns),12):
                cols=list(m.columns[start:start+12]);n=min(4,len(cols));rows=int(np.ceil(len(cols)/n))
                f,axs=plt.subplots(rows,n,figsize=(n*1.7,rows*1.7),squeeze=False,layout="constrained")
                for a,k in zip(axs.ravel(),cols):
                    h=a.scatter(t.x,t.y,c=m[k],vmin=0,vmax=1,cmap="viridis",s=6,linewidths=0,rasterized=True)
                    a.set_aspect("equal");a.invert_yaxis();a.axis("off");a.set_title(k)
                for a in axs.ravel()[len(cols):]:a.axis("off")
                f.colorbar(h,ax=list(axs.ravel()),label="Fraction",shrink=.65);c.save(f,"deconvolution_atlas_"+suffix+"__"+str(start//12+1))
    Z=c.read("registered_sections","dataset sample spot_id x y z domain")
    if Z is not None:
        numeric(Z,["x","y","z"]);require_unique(Z,["dataset","sample","spot_id"])
        if Z.domain.isna().any():raise ValueError("Missing section domain")
        for ds,g in Z.groupby("dataset"):
            pal=categorical(g.domain)
            f=plt.figure(figsize=(5,4),layout="constrained");a=f.add_subplot(projection="3d")
            for d,t in g.groupby("domain"):
                a.scatter(t.x,t.y,t.z,c=pal[d],s=3,alpha=.75,linewidths=0,label=d,rasterized=True)
            ranges=np.ptp(g[["x","y","z"]].to_numpy(float),axis=0);a.set_box_aspect(np.maximum(ranges,1e-9))
            a.set(xlabel="Registered x",ylabel="Registered y",zlabel="Registered z")
            a.legend(bbox_to_anchor=(1.05,1),fontsize=5,ncol=1 if len(pal)<16 else 2);c.save(f,"serial_sections_3d_"+safe(ds))
            # Orthogonal projections of registered points, not interpolated tissue.
            f,axs=plt.subplots(1,3,figsize=(8,3),layout="constrained")
            for a,(x,y) in zip(axs,[("x","y"),("x","z"),("y","z")]):
                a.scatter(g[x],g[y],c=g.domain.map(pal),s=3,linewidths=0,rasterized=True);a.set(xlabel=x,ylabel=y,aspect="equal")
            c.save(f,"serial_section_projections_"+safe(ds))
    C=c.read("contours","dataset sample level domain polygon vertex x y")
    if C is not None:
        numeric(C,["vertex","x","y"]);require_unique(C,["dataset","sample","level","domain","polygon","vertex"])
        for suffix,g in groups(C):
            pal=categorical(g.domain)
            def draw(a,t):
                for (d,p),z in t.groupby(["domain","polygon"]):
                    xy=z.sort_values("vertex")[["x","y"]].to_numpy()
                    if len(np.unique(xy,axis=0))<3:raise ValueError("Contour needs >=3 distinct vertices")
                    xy=np.vstack([xy,xy[0]])
                    a.plot(xy[:,0],xy[:,1],lw=.8,c=pal[d])
                a.set_aspect("equal");a.invert_yaxis();a.axis("off")
            levels=sorted(g.level.unique(),key=str);n=min(3,len(levels))
            for start in range(0,len(levels),9):
                block=levels[start:start+9];rows=int(np.ceil(len(block)/n))
                f,axs=plt.subplots(rows,n,figsize=(n*2.6,rows*2.5),squeeze=False,layout="constrained")
                for a,l in zip(axs.ravel(),block):
                    draw(a,g[g.level==l]);a.set_xlim(g.x.min(),g.x.max());a.set_ylim(g.y.max(),g.y.min());a.set_title(str(l))
                for a in axs.ravel()[len(block):]:a.axis("off")
                f.legend(handles=[Patch(facecolor=pal[d],label=d) for d in pal],loc="outside lower center",ncol=min(len(pal),6),fontsize=5)
                c.save(f,"multiscale_contours_"+suffix+"__"+str(start//9+1))
