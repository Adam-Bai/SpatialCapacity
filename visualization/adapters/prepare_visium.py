"""Join 10x Space Ranger positions to an explicit spot metadata CSV.
Reads standard Visium positions (headerless legacy or named CSV).
Does not assume any annotation, tissue label, or capacity."""
import argparse,json,shutil
from pathlib import Path
import numpy as np
import pandas as pd

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--spatial-dir",type=Path,required=True)
    p.add_argument("--metadata",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--dataset",required=True);p.add_argument("--sample",required=True)
    p.add_argument("--barcode",default="spot_id");p.add_argument("--reference",default="reference");p.add_argument("--capacity",default="capacity")
    p.add_argument("--image",choices=["hires","lowres","none"],default="hires")
    p.add_argument("--overwrite",action="store_true")
    a=p.parse_args()
    columns=["barcode","in_tissue","array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres"]
    modern=a.spatial_dir/"tissue_positions.csv";legacy=a.spatial_dir/"tissue_positions_list.csv"
    if modern.exists():pos=pd.read_csv(modern,dtype={"barcode":str})
    elif legacy.exists():pos=pd.read_csv(legacy,header=None,names=columns,dtype={"barcode":str})
    else:raise FileNotFoundError("No standard Visium positions CSV; HD parquet is not supported here")
    if not set(columns)<=set(pos):raise ValueError("Missing positions columns")
    if pos.barcode.isna().any() or pos.barcode.duplicated().any():raise ValueError("Duplicate/missing barcodes")
    m=pd.read_csv(a.metadata,dtype={a.barcode:str})
    if not {a.barcode,a.reference,a.capacity}<=set(m):raise ValueError("Missing metadata columns")
    if m[a.barcode].isna().any() or m[a.barcode].duplicated().any():raise ValueError("Duplicate/missing metadata barcodes")
    j=m.merge(pos,left_on=a.barcode,right_on="barcode",how="left",validate="one_to_one",indicator=True)
    if (j._merge!="both").any() or (j.in_tissue!=1).any():raise ValueError("Metadata includes unmatched/off-tissue spots")
    scale=1.0;src=None
    if a.image!="none":
        sf=json.loads((a.spatial_dir/"scalefactors_json.json").read_text())
        scale=float(sf["tissue_"+a.image+"_scalef"])
        src=a.spatial_dir/("tissue_"+a.image+"_image.png")
        if not np.isfinite(scale) or scale<=0:raise ValueError("Invalid scale")
    x=pd.to_numeric(j.pxl_col_in_fullres,errors="raise")*scale;y=pd.to_numeric(j.pxl_row_in_fullres,errors="raise")*scale
    cap=pd.to_numeric(j[a.capacity],errors="raise")
    if not np.isfinite(np.c_[x,y,cap]).all() or (cap<0).any():raise ValueError("Invalid coordinates/capacity")
    s=pd.DataFrame({"dataset":a.dataset,"sample":a.sample,"spot_id":j[a.barcode],"x":x,"y":y,"reference":j[a.reference],"capacity":cap})
    for col in ["umi","n_genes","mito_pct","RNA","Histology","Spatial","entropy","conflict"]:
        if col in j:s[col]=pd.to_numeric(j[col],errors="raise")
    if src:
        from PIL import Image
        with Image.open(src) as im:w,h=im.size
        if (x<0).any() or (y<0).any() or (x>=w).any() or (y>=h).any():raise ValueError("Registered spot out of bounds")
    targets=[a.output/"spots.csv",a.output/"adapter_manifest.json"]
    if src:targets.extend([a.output/src.name,a.output/"images.csv"])
    if not a.overwrite and any(t.exists() for t in targets):raise FileExistsError("Output exists; use fresh directory or --overwrite")
    a.output.mkdir(parents=True,exist_ok=True);s.to_csv(a.output/"spots.csv",index=False)
    if src:
        dest=a.output/src.name
        if src.resolve()!=dest.resolve():shutil.copy2(src,dest)
        pd.DataFrame([{"dataset":a.dataset,"sample":a.sample,"image_path":src.name}]).to_csv(a.output/"images.csv",index=False)
    (a.output/"adapter_manifest.json").write_text(json.dumps({"positions":str(modern if modern.exists() else legacy),"metadata":str(a.metadata),"dataset":a.dataset,"sample":a.sample,"coordinate_scale":scale,"image":a.image,"n_spots":len(s),"reference_column":a.reference,"capacity_column":a.capacity},indent=2))
    print("Prepared",len(s),"registered Visium spots")
if __name__=="__main__":main()
