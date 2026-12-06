"""Export descriptive domain markers and paired donor pseudobulk from raw counts.
No spot-level hypothesis testing. Domain labels are explicitly supplied."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse

def raw_counts(a,layer):
    X=a.X if layer=="X" else a.layers[layer]
    X=sparse.csr_matrix(X)
    X.sum_duplicates();X.eliminate_zeros()
    if not np.isfinite(X.data).all() or (X.data<0).any() or not np.allclose(X.data,np.rint(X.data),rtol=0,atol=1e-6):
        raise ValueError("Raw nonnegative integer counts required; do not use log-normalized X")
    return X.astype(np.int64)
def get_column(a,k):
    if k not in a.obs:raise ValueError("Missing obs column: "+k)
    return a.obs[k].astype("string")
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("h5ad",type=Path)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--layer",required=True,help="Explicit raw count layer, or X")
    p.add_argument("--domain",required=True,help="Explicit obs label column")
    p.add_argument("--donor",help="Independent biological unit (not spot, slide or seed)")
    p.add_argument("--target");p.add_argument("--comparison")
    p.add_argument("--min-spots",type=int,default=20)
    p.add_argument("--marker-gene",action="append",default=[],help="Exact var_name; repeat; no automatic marker selection")
    p.add_argument("--scale",type=float,default=1e4)
    args=p.parse_args()
    if args.min_spots<1 or not np.isfinite(args.scale) or args.scale<=0:raise ValueError("Invalid threshold or scale")
    if bool(args.target)!=bool(args.comparison) or (args.target and not args.donor):raise ValueError("Pseudobulk requires target, comparison, and donor")
    if args.target and args.target==args.comparison:raise ValueError("Target and comparison must differ")
    if not args.marker_gene and not args.target:raise ValueError("Request marker genes or a paired contrast")
    if args.output.exists() and any(args.output.iterdir()):raise FileExistsError("Use an empty analysis output directory")
    import anndata as ad
    a=ad.read_h5ad(args.h5ad)
    if not a.obs_names.is_unique or not a.var_names.is_unique:raise ValueError("Unique spot and gene identifiers required")
    X=raw_counts(a,args.layer);domain=get_column(a,args.domain);lib=np.asarray(X.sum(axis=1)).ravel()
    if (lib<=0).any():raise ValueError("Zero library spots: apply documented QC before analysis")
    valid=domain.notna()&(domain!="")
    if not valid.any():raise ValueError("No domain labels")
    args.output.mkdir(parents=True,exist_ok=True)
    manifest={"source":str(args.h5ad.resolve()),"layer":args.layer,"domain":args.domain,"donor":args.donor,"target":args.target,"comparison":args.comparison,"min_spots":args.min_spots,"marker_scale":args.scale,"marker_summary":"mean log1p(library-normalized counts); fraction raw count > 0; descriptive only","n_obs":a.n_obs,"n_labeled":int(valid.sum()),"n_genes":a.n_vars}
    if args.marker_gene:
        genes=args.marker_gene
        if len(set(genes))!=len(genes) or not set(genes)<=set(a.var_names):raise ValueError("Duplicate or missing marker gene")
        idx=a.var_names.get_indexer(genes);Y=X[:,idx].astype(float)
        Z=Y.multiply((args.scale/lib)[:,None]).tocsr();Z.data=np.log1p(Z.data)
        rows=[]
        for d in sorted(domain[valid].unique()):
            ix=(domain==d).fillna(False).to_numpy(dtype=bool)
            means=np.asarray(Z[ix].mean(axis=0)).ravel();frac=np.asarray((Y[ix]>0).mean(axis=0)).ravel()
            rows.extend((str(d),g,float(m),float(f)) for g,m,f in zip(genes,means,frac))
        pd.DataFrame(rows,columns=["domain","gene","mean_expression","fraction"]).to_csv(args.output/"markers.csv",index=False)
        manifest["marker_genes"]=genes
    if args.target:
        donor=get_column(a,args.donor)
        relevant=domain.isin([args.target,args.comparison])
        if (donor[relevant].isna()|(donor[relevant]=="")).any():raise ValueError("Missing independent donor ID in contrast")
        qc=[];counts=[];meta=[];excluded=[]
        for d in sorted(donor[relevant].unique()):
            masks=[((donor==d)&(domain==g)).fillna(False).to_numpy(dtype=bool) for g in [args.comparison,args.target]]
            sizes=[int(x.sum()) for x in masks];keep=min(sizes)>=args.min_spots
            qc.append((str(d),*sizes,keep))
            if not keep:excluded.append(str(d));continue
            for group,mask,n in zip(["comparison","target"],masks,sizes):
                sid="PB%04d"%(len(meta)+1)
                counts.append(np.asarray(X[mask].sum(axis=0)).ravel())
                meta.append((sid,str(d),group,n))
        pd.DataFrame(qc,columns=["donor","comparison_spots","target_spots","included"]).to_csv(args.output/"pseudobulk_qc.csv",index=False)
        if len(meta)<6:raise ValueError("At least 3 eligible paired independent donors required; see pseudobulk_qc.csv. Single slice is descriptive only.")
        md=pd.DataFrame(meta,columns=["sample_id","donor","group","n_spots"])
        matrix=pd.DataFrame(np.stack(counts,axis=1),columns=md.sample_id);matrix.insert(0,"gene",a.var_names.astype(str))
        matrix.to_csv(args.output/"pseudobulk_counts.csv",index=False);md.to_csv(args.output/"pseudobulk_samples.csv",index=False)
        manifest.update(n_paired_donors=len(meta)//2,excluded_donors=excluded,contrast="target minus comparison")
    (args.output/"counts_manifest.json").write_text(json.dumps(manifest,indent=2))
    print("Exported",args.output)
if __name__=="__main__":main()
