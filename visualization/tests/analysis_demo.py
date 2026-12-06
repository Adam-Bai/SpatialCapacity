"""Synthetic-only tests for the v0.5 analysis interfaces."""
import argparse,sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"analysis"))
from ora import bh
from spatial_variation import run

def main():
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    out=a.output
    if out.exists() and any(out.iterdir()):raise FileExistsError("Use empty test directory")
    out.mkdir(parents=True,exist_ok=True)
    assert np.allclose(bh([.01,.04,.03]),[.03,.04,.04])
    # Known line-graph check: smooth increasing expression has positive I.
    n=12;g=pd.DataFrame({"spot_id":[str(i) for i in range(n)],"gene":"SyntheticGradient","expression":np.arange(n)})
    e=pd.DataFrame({"spot_a":[str(i) for i in range(n-1)],"spot_b":[str(i+1) for i in range(n-1)]})
    r=run(g,e,99,42);assert r.iloc[0].moran_I>0 and .01<=r.iloc[0].pvalue<=1
    assert np.isclose(r.iloc[0].moran_I,0.8181818181818182)
    pd.concat([g,g.assign(gene="SyntheticConstant",expression=2)],ignore_index=True).assign(dataset="Synthetic",sample="S1").to_csv(out/"gene_spatial.csv",index=False)
    e.assign(dataset="Synthetic",sample="S1").to_csv(out/"spatial_edges.csv",index=False)
    # Fixed synthetic DE fixture for ORA, independent of stochastic edgeR test.
    genes=["SyntheticGene%03d"%i for i in range(80)]
    pd.DataFrame({"gene":genes,"log2FC":[2]*10+[0]*70,"padj":[.001]*10+[1]*70}).to_csv(out/"known_de.csv",index=False)
    pd.DataFrame({"gene":genes}).to_csv(out/"known_universe.csv",index=False)
    (out/"synthetic.gmt").write_text("SyntheticHit\tfixture\t"+"\t".join(genes[:15])+"\nSyntheticNoHit\tfixture\t"+"\t".join(genes[30:50])+"\n")
    try:
        import anndata as ad
    except ImportError:
        print("Pure Python unit checks passed; AnnData fixture skipped (optional dependency missing)");return
    rng=np.random.default_rng(42);obs=[];X=[]
    for d in range(4):
        for group in ["A","B"]:
            for i in range(24):
                rate=np.full(80,3.0);rate[:10]=12 if group=="B" else 3
                X.append(rng.poisson(rate));obs.append(("SyntheticDonor"+str(d),group))
    o=pd.DataFrame(obs,columns=["donor","domain"],index=["Spot"+str(i) for i in range(len(obs))])
    ad.AnnData(X=sparse.csr_matrix(X),obs=o,var=pd.DataFrame(index=genes)).write_h5ad(out/"synthetic.h5ad")
    print("Synthetic checks and fixture generation passed")
if __name__=="__main__":main()
