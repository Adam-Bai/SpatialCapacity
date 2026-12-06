"""Compose single-page PDF panels into a fixed millimeter layout, retaining vector content.
Optional dependency: pypdf. No automatic panel selection or cropping."""
import argparse,io,json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pypdf import PdfReader,PdfWriter,Transformation
PT=72/25.4
def assemble(root,layout,output):
    root=Path(root).resolve();spec=json.loads(Path(layout).read_text());output=Path(output)
    width=float(spec["width_mm"]);height=float(spec["height_mm"])
    if min(width,height)<=0:raise ValueError("Invalid figure dimensions")
    panels=spec["panels"];boxes=[];labels=set()
    for p in panels:
        x,y,w,h=map(float,[p["x_mm"],p["y_mm"],p["width_mm"],p["height_mm"]])
        if min(x,y)<0 or min(w,h)<=0 or x+w>width+1e-6 or y+h>height+1e-6:raise ValueError("Panel outside canvas")
        for a,b,c,d in boxes:
            if x<a+c and x+w>a and y<b+d and y+h>b:raise ValueError("Overlapping panels")
        boxes.append((x,y,w,h))
        lab=str(p.get("label",""))
        if lab and lab in labels:raise ValueError("Duplicate panel label")
        labels.add(lab)
    writer=PdfWriter();page=writer.add_blank_page(width=width*PT,height=height*PT);readers=[]
    fig=plt.figure(figsize=(width/25.4,height/25.4))
    plt.rcParams.update({"pdf.fonttype":42,"font.family":"sans-serif","font.sans-serif":["Arial","Liberation Sans","DejaVu Sans"]})
    for p,(x,y,w,h) in zip(panels,boxes):
        src=(root/p["file"]).resolve()
        if not src.is_relative_to(root) or not src.is_file() or src.suffix.lower()!=".pdf":raise ValueError("Invalid panel: "+str(src))
        r=PdfReader(src);readers.append(r)
        if len(r.pages)!=1:raise ValueError("Expected one page: "+str(src))
        q=r.pages[0];q.transfer_rotation_to_content()
        cb=q.cropbox;sw=float(cb.width);sh=float(cb.height);lab=str(p.get("label",""));reserve=4 if lab else 0
        if min(sw,sh)<=0 or h<=reserve:raise ValueError("Invalid panel size")
        scale=min(w*PT/sw,(h-reserve)*PT/sh)
        tx=x*PT+(w*PT-sw*scale)/2;ty=(height-y-h)*PT+((h-reserve)*PT-sh*scale)/2
        t=Transformation().translate(-float(cb.left),-float(cb.bottom)).scale(scale).translate(tx,ty)
        page.merge_transformed_page(q,t,expand=False)
        if lab:fig.text(x/width,1-(y+0.6)/height,lab,fontsize=8,fontweight="bold",va="top",ha="left")
    if spec.get("demo",False):fig.text(.995,.002,"SYNTHETIC DEMO - NOT RESULTS",ha="right",fontsize=5,color="#777777")
    # Merge labels with transparent background over vector panels.
    buf=io.BytesIO();fig.savefig(buf,format="pdf",transparent=True);plt.close(fig);buf.seek(0)
    overlay=PdfReader(buf);page.merge_page(overlay.pages[0],expand=False)
    output.parent.mkdir(parents=True,exist_ok=True)
    with output.open("wb") as handle:writer.write(handle)
    print("Assembled:",output)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",required=True,type=Path);p.add_argument("--layout",required=True,type=Path);p.add_argument("--output",required=True,type=Path);a=p.parse_args();assemble(a.root,a.layout,a.output)
