"""Export explicit AnnData fields into the existing plotting schema.
No normalization, clustering, coordinate guessing, or automatic label selection."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse

def obs(a,key):
    if key not in a.obs:raise ValueError("Missing obs field: "+key)
    return a.obs[key].to_numpy()
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("h5ad",type=Path);p.add_argument("--output",type=Path,required=True)
    p.add_argument("--dataset",required=True);p.add_argument("--sample",required=True)
    p.add_argument("--reference",required=True,help="obs column of independent reference labels")
    p.add_argument("--capacity",required=True,help="obs column of observed allocated dimensions")
    p.add_argument("--spatial-key",default="spatial")
    p.add_argument("--embedding-key",help="Explicit precomputed two-dimensional embedding key")
    p.add_argument("--prediction",action="append",default=[],metavar="METHOD=OBS_COLUMN")
    p.add_argument("--seed",type=int,default=0)
    p.add_argument("--field",action="append",default=[],metavar="OUTPUT_COLUMN=OBS_COLUMN")
    p.add_argument("--gene",action="append",default=[],help="Exact var_name, repeatable")
    p.add_argument("--layer",help="Explicit expression layer; otherwise X")
    p.add_argument("--graph",help="Explicit obsp key; requires symmetric graph")
    p.add_argument("--image",type=Path,help="Already registered image matching spatial coordinates")
    p.add_argument("--overwrite",action="store_true")
    args=p.parse_args()
    import anndata as ad
    a=ad.read_h5ad(args.h5ad)
    if not a.obs_names.is_unique:raise ValueError("Duplicate spot IDs")
    if not a.var_names.is_unique:raise ValueError("Duplicate gene IDs")
    xy=np.asarray(a.obsm[args.spatial_key],float)
    if xy.shape!=(a.n_obs,2) or not np.isfinite(xy).all():raise ValueError("Expected finite N x 2 coordinates")
    cap=pd.to_numeric(obs(a,args.capacity),errors="raise")
    if not np.isfinite(cap).all() or (cap<0).any():raise ValueError("Invalid capacity")
    base=pd.DataFrame({"dataset":args.dataset,"sample":args.sample,"spot_id":a.obs_names.astype(str)})
    s=base.assign(x=xy[:,0],y=xy[:,1],reference=obs(a,args.reference),capacity=cap)
    allowed={"umi","entropy","RNA","Histology","Spatial","conflict","n_genes","mito_pct"}
    for item in args.field:
        dst,src=item.split("=",1)
        if dst not in allowed:raise ValueError("Unsupported extra field: "+dst)
        s[dst]=pd.to_numeric(obs(a,src),errors="raise")
    tables={"spots":s}
    if args.prediction:
        rows=[];methods=set()
        for item in args.prediction:
            method,col=item.split("=",1)
            if not method or method in methods:raise ValueError("Duplicate/empty method")
            methods.add(method);lab=obs(a,col)
            rows.append(base.assign(method=method,seed=args.seed,cluster=lab))
        tables["predictions"]=pd.concat(rows,ignore_index=True)
    if args.embedding_key:
        emb=np.asarray(a.obsm[args.embedding_key],float)
        if emb.shape!=(a.n_obs,2) or not np.isfinite(emb).all():raise ValueError("Invalid embedding")
        tables["embedding"]=base.assign(UMAP1=emb[:,0],UMAP2=emb[:,1],reference=s.reference)
    if args.gene:
        if len(set(args.gene))!=len(args.gene):raise ValueError("Duplicate requested gene")
        missing=set(args.gene)-set(a.var_names)
        if missing:raise ValueError("Missing genes: "+str(sorted(missing)))
        idx=a.var_names.get_indexer(args.gene)
        X=a.layers[args.layer] if args.layer else a.X
        if X is None:raise ValueError("Expression matrix missing")
        rows=[]
        for k,gene in zip(idx,args.gene):
            v=X[:,k];v=v.toarray().ravel() if sparse.issparse(v) else np.asarray(v).ravel()
            if not np.isfinite(v).all():raise ValueError("Invalid expression for "+gene)
            rows.append(base.assign(gene=gene,expression=v))
        tables["gene_spatial"]=pd.concat(rows,ignore_index=True)
    if args.graph:
        G=sparse.csr_matrix(a.obsp[args.graph]);G.eliminate_zeros()
        if G.shape!=(a.n_obs,a.n_obs):raise ValueError("Invalid graph shape")
        G=G.astype(bool)
        if (G!=G.T).nnz:raise ValueError("Graph support is not symmetric")
        if G.diagonal().any():raise ValueError("Graph has self edges")
        u,v=sparse.triu(G,k=1).nonzero();ids=a.obs_names.to_numpy()
        tables["spatial_edges"]=pd.DataFrame({"dataset":args.dataset,"sample":args.sample,"spot_a":ids[u],"spot_b":ids[v]})
    image_dest=None
    if args.image:
        from PIL import Image
        with Image.open(args.image) as im:
            w,h=im.size
        if (xy[:,0]<0).any() or (xy[:,1]<0).any() or (xy[:,0]>=w).any() or (xy[:,1]>=h).any():raise ValueError("Coordinates outside registered image")
        image_dest=args.output/("registered"+args.image.suffix.lower())
        tables["images"]=pd.DataFrame([{"dataset":args.dataset,"sample":args.sample,"image_path":image_dest.name}])
    targets=[args.output/(k+".csv") for k in tables]+[args.output/"adapter_manifest.json"]
    if image_dest:targets.append(image_dest)
    if not args.overwrite and any(t.exists() for t in targets):raise FileExistsError("Output exists; use fresh directory or --overwrite")
    args.output.mkdir(parents=True,exist_ok=True)
    for k,d in tables.items():d.to_csv(args.output/(k+".csv"),index=False)
    if image_dest:
        import shutil
        if args.image.resolve()!=image_dest.resolve():shutil.copy2(args.image,image_dest)
    manifest={"source":str(args.h5ad.resolve()),"dataset":args.dataset,"sample":args.sample,"reference":args.reference,"capacity":args.capacity,"spatial_key":args.spatial_key,"embedding_key":args.embedding_key,"prediction":args.prediction,"seed":args.seed,"fields":args.field,"expression_layer":args.layer or "X","genes":args.gene,"graph":args.graph,"tables":{k:len(v) for k,v in tables.items()}}
    (args.output/"adapter_manifest.json").write_text(json.dumps(manifest,indent=2))
    print("Prepared",len(tables),"tables;",a.n_obs,"spots")
if __name__=="__main__":main()
