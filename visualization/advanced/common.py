"""Shared plotting utilities. All figures consume supplied observations only."""
import json,re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
CFG=json.loads((ROOT/"config/palette.json").read_text())
COLORS=CFG["model"]
plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","Liberation Sans","DejaVu Sans"],"font.size":7,"axes.labelsize":7,"axes.titlesize":8,"axes.linewidth":.65,"axes.spines.top":False,"axes.spines.right":False,"xtick.labelsize":6,"ytick.labelsize":6,"legend.fontsize":6,"legend.frameon":False,"pdf.fonttype":42,"svg.fonttype":"none","savefig.facecolor":"white","savefig.dpi":600})
def safe(v): return re.sub(r"[^a-zA-Z0-9_.-]","_",str(v))
def figax(w=3.5,h=2.6): return plt.subplots(figsize=(w,h),layout="constrained")
def color(v): return COLORS.get(str(v),"#A6ADB4")
def categorical(labels):
    labels=sorted(set(map(str,labels)))
    if len(labels)<=20: cs=CFG["categorical20"][:len(labels)]
    else:
        import glasbey
        cs=glasbey.create_palette(palette_size=len(labels))
    return dict(zip(labels,cs))
def groups(d):
    for (ds,s),g in d.groupby(["dataset","sample"],sort=True):
        yield safe(ds)+"__"+safe(s),g
def heat(ax,mat,cmap="viridis",center=False):
    kw={}
    if center:
        lim=np.nanmax(np.abs(mat.to_numpy(dtype=float)))
        lim=max(float(lim),1e-9); kw={"vmin":-lim,"vmax":lim}
    im=ax.imshow(mat,cmap=cmap,aspect="auto",**kw)
    ax.set_xticks(range(len(mat.columns)),mat.columns,rotation=90,fontsize=5)
    ax.set_yticks(range(len(mat.index)),mat.index,fontsize=5)
    return im
def require_unique(d,keys):
    if d.duplicated(keys).any(): raise ValueError("Duplicate keys: "+str(keys))
def numeric(d,cols):
    for c in cols:
        d[c]=pd.to_numeric(d[c],errors="raise")
        if not np.isfinite(d[c]).all(): raise ValueError("Non-finite "+c)
    return d
class Context:
    def __init__(self,args):
        self.input=args.input.resolve();self.output=args.output;self.output.mkdir(parents=True,exist_ok=True)
        self.demo=args.demo;self.seed=args.seed;self.formats=args.formats.split(",");self.made=[];self.skipped=[]
        if self.input.name in {"demo","demo_v2"} and not self.demo: raise ValueError("Demo requires --demo")
        if not set(self.formats)<= {"pdf","svg","png","tiff"}: raise ValueError("Unsupported format")
    def read(self,n,cols):
        p=self.input/(n+".csv")
        if not p.exists(): self.skipped.append(n+": missing");return None
        d=pd.read_csv(p,dtype={c:str for c in ["dataset","sample","spot_id","spot_a","spot_b","reference","cluster","domain","coordinate","gene","unit","sender_spot","receiver_spot","ligand","receptor","gene_a","gene_b","regulator","target","modality","lineage","space","node","node_a","node_b","cell_type","level","polygon","analysis","parent","child","term"]})
        missing=set(cols.split())-set(d)
        if missing or d.empty: raise ValueError(str(p)+": missing "+str(missing)+" or empty")
        return d
    def save(self,f,n):
        if self.demo: f.text(.99,.005,"SYNTHETIC DEMO - NOT RESULTS",ha="right",fontsize=5,color="#777777")
        for e in self.formats: f.savefig(self.output/(n+"."+e),dpi=600,bbox_inches="tight")
        plt.close(f);self.made.append(n)
    def finish(self):
        (self.output/"advanced_manifest.json").write_text(json.dumps({"demo":self.demo,"produced":self.made,"skipped":self.skipped},indent=2))
        print("Advanced Python:",len(self.made),"panels;",len(self.skipped),"missing optional inputs")
