"""Synthetic plotting examples. Not research data."""
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score
P=Path(__file__).resolve().parents[1]/"source_data"/"demo_v2";P.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(27);ds="Synthetic20";s="SyntheticSlice"
def write(name,rows,cols):pd.DataFrame(rows,columns=cols.split()).to_csv(P/(name+".csv"),index=False)
spots=[];preds=[];metrics=[];refs=[];edges=[];embed=[]
for i in range(100):
    y,x=divmod(i,10);d="D%02d"%(1+4*(x//2)+min(y//3,3));refs.append(d)
    spots.append([ds,s,str(i),10+x*10,10+y*10,d,int(rng.integers(5,40)),int(rng.integers(1000,9000)),*rng.random(5)])
    embed.append([ds,s,str(i),x+rng.normal(0,.2),y+rng.normal(0,.2),d])
    if x<9:edges.append([ds,s,str(i),str(i+1)])
    if y<9:edges.append([ds,s,str(i),str(i+10)])
labels=sorted(set(refs))
for m,e in [("Fixed",.25),("SpatialCapacity",.15)]:
    for seed in range(2):
        pred=np.array(refs);mask=rng.random(100)<e;pred[mask]=rng.choice(labels,mask.sum())
        metrics.append([ds,s,m,seed,adjusted_rand_score(refs,pred),normalized_mutual_info_score(refs,pred),rng.uniform(1,10),rng.uniform(1,2),rng.uniform(10,30)])
        preds.extend([ds,s,str(i),m,seed,p] for i,p in enumerate(pred))
write("spots",spots,"dataset sample spot_id x y reference capacity umi entropy RNA Histology Spatial conflict")
write("predictions",preds,"dataset sample spot_id method seed cluster")
write("metrics",metrics,"dataset sample method seed ARI NMI seconds memory_gb mean_dim")
write("embedding",embed,"dataset sample spot_id UMAP1 UMAP2 reference")
write("spatial_edges",edges,"dataset sample spot_a spot_b")
# Artificial checkerboard, not tissue.
im=np.full((112,112,3),240,np.uint8);im[::10,:,1]=210;im[:,::10,0]=210
Image.fromarray(im).save(P/"synthetic_image.png")
write("images",[[ds,s,"synthetic_image.png"]],"dataset sample image_path")
write("rois",[[ds,s,"predefined",10,55,10,55]],"dataset sample roi xmin xmax ymin ymax")
write("gene_spatial",[[ds,s,str(i),"SyntheticGene",rng.random()] for i in range(100)],"dataset sample spot_id gene expression")
write("neighborhood",[[ds,s,a,b,rng.normal()] for a in labels[:5] for b in labels[:5]],"dataset sample domain_a domain_b zscore")
write("capacity_trace",[[ds,s,t,c,rng.integers(5,30)] for t in range(4) for c in labels[:4]],"dataset sample step component capacity")
write("dimension_support",[[ds,s,c,k,rng.integers(0,2)] for c in labels[:4] for k in range(20)],"dataset sample component coordinate active")
write("pair_audit",[[ds,s,t,*rng.integers(10,80,4)] for t in range(4)],"dataset sample step GoodMerge GoodSplit BadMerge BadSplit")
write("optimization",[[ds,s,m,t,1/(t+1)+rng.random()/10] for t in range(6) for m in ["Fixed","SpatialCapacity"]],"dataset sample method step objective")
write("theory",[[ds,s,i+rng.normal(),i] for i in range(10)],"dataset sample observed predicted")
write("budget",[[ds,s,m,b,rng.uniform(.3,.8),b/10] for m in ["Fixed","SpatialCapacity"] for b in [8,16,32]],"dataset sample arm budget ARI seconds")
write("ablation",[[ds,s,m,rng.uniform(.3,.8)] for m in ["Full","No RNA","Fixed capacity"]],"dataset sample arm ARI")
write("robustness",[[ds,s,m,"RNA dropout",v,rng.uniform(.3,.8),rng.uniform(.3,.8)] for m in ["Fixed","SpatialCapacity"] for v in [0,.1,.2]],"dataset sample method perturbation level ARI NMI")
write("sensitivity",[[ds,s,x,y,rng.random()] for x in [1,2,3] for y in [1,2,3]],"dataset sample parameter_x parameter_y ARI")
write("effects",[[ds,"Synthetic contrast","Synthetic unit",.1,-.01,.21]],"dataset contrast unit effect lower upper")
write("class_metrics",[[ds,s,c,m,refs.count(c),rng.random(),rng.random()] for c in labels for m in ["Fixed","SpatialCapacity"]],"dataset sample domain method n recall f1")
write("gsea_curve",[["Synthetic pathway",i,np.sin(i/20),int(i%11==0)] for i in range(100)],"term rank running_score hit")
write("composition",[[ds,s,g,c,v] for g in ["A","B"] for c,v in zip(["X","Y"],[.6,.4])],"dataset sample group category fraction")
write("gene_network",[[t,g,rng.random()] for t in ["Pathway A","Pathway B"] for g in ["Gene1","Gene2","Gene3"]],"term gene weight")
write("ligand_receptor",[[ds,s,a,b,"Ligand1","Receptor1",rng.random()] for a in ["A","B"] for b in ["A","B"]],"dataset sample sender receiver ligand receptor score")
write("markers",[[d,"Gene%d"%i,rng.random(),rng.random()] for d in labels[:5] for i in range(8)],"domain gene mean_expression fraction")
write("domain_annotations",[[d,rng.uniform(5,30),refs.count(d),"Family"+str(i%2)] for i,d in enumerate(labels[:5])],"domain capacity n family")
write("pathway_scores",[[t,i,rng.normal()] for t in ["A","B","C"] for i in range(15)],"term unit score")
write("correlations",[[a,b,1 if a==b else .2] for a in ["RNA","Capacity"] for b in ["RNA","Capacity"]],"feature_a feature_b r")
write("de",[[f"Gene{i}",rng.normal(),rng.random()] for i in range(20)],"gene log2FC padj")
write("enrichment",[[f"Term{i}",rng.random(),rng.integers(1,20),rng.random()/10] for i in range(5)],"term gene_ratio count padj")
write("transitions",[["D01","P01",3],["D02","P01",1],["D02","P02",4]],"reference predicted count")
write("gene_sets",[["Gene1","SetA"],["Gene2","SetA"],["Gene2","SetB"],["Gene3","SetB"]],"gene set")
print(P)

# v0.4 supplied synthetic profiles; no biological meaning.
write("spatial_axis",[[ds,s,"SyntheticAxis",str(i),float(i%10)] for i in range(100)],"dataset sample axis spot_id distance")
write("expression_distribution",[[ds,s,c,"Gene"+str(j),str(i),rng.random()] for c in labels[:5] for j in range(3) for i in range(8)],"dataset sample domain gene unit expression")

# Additional synthetic visual examples. No model or biological inference.
write("communication_edges",[[ds,s,str(i),str(i+1),"SyntheticLigand","SyntheticReceptor",rng.random()] for i in range(0,80,3) if i%10!=9],"dataset sample sender_spot receiver_spot ligand receptor score")
write("coexpression_edges",[[ds,s,"Gene"+str(i),"Gene"+str(j),rng.uniform(-1,1)] for i in range(6) for j in range(i+1,6)],"dataset sample gene_a gene_b weight")
write("regulon_edges",[[ds,s,"TF"+str(i),"Gene"+str(j),rng.uniform(-1,1)] for i in range(2) for j in range(6)],"dataset sample regulator target weight")
write("wnn_edges",[[*e,m,rng.random()] for e in edges[:40] for m in ["RNA","Histology"]],"dataset sample spot_a spot_b modality weight")
write("pseudotime",[[ds,s,str(i),"SyntheticLineage",i%10/9] for i in range(100)],"dataset sample spot_id lineage pseudotime")
write("trajectory_nodes",[[ds,s,"spatial",n,x,y] for n,x,y in [("Root",10,50),("Branch",50,50),("TipA",100,20),("TipB",100,80)]],"dataset sample space node x y")
write("trajectory_edges",[[ds,s,"spatial",a,b] for a,b in [("Root","Branch"),("Branch","TipA"),("Branch","TipB")]],"dataset sample space node_a node_b")
write("velocity",[[ds,s,"spatial",str(i),10+(i%10)*10,10+(i//10)*10,3,float(np.sin(i/10))*3] for i in range(100)],"dataset sample space spot_id x y vx vy")
mix=rng.dirichlet([1,1,1],size=100)
write("deconvolution",[[ds,s,str(i),"SyntheticType"+str(j),float(mix[i,j]),3.5] for i in range(100) for j in range(3)],"dataset sample spot_id cell_type fraction radius")
write("registered_sections",[[ds,"Slice"+str(z),str(i),10+(i%10)*10,10+(i//10)*10,z*18,refs[i]] for z in range(3) for i in range(100)],"dataset sample spot_id x y z domain")
write("contours",[[ds,s,l,d,d,k,x,y] for l,d,box in [("Coarse","RegionA",[(10,10),(100,10),(100,100),(10,100)]),("Fine","RegionB",[(10,10),(55,10),(55,100),(10,100)]),("Fine","RegionC",[(55,10),(100,10),(100,100),(55,100)])] for k,(x,y) in enumerate(box)],"dataset sample level domain polygon vertex x y")
write("enrichment_tree",[["SyntheticAnalysis",p,ch,v] for p,ch,v in [("Root","BranchA",.4),("Root","BranchB",.6),("BranchA","Term1",.2),("BranchA","Term2",.9),("BranchB","Term3",.5)]],"analysis parent child score")

write("velocity_grid",[[ds,s,"spatial",x,y,3,float(np.sin(x/30))*2] for x in range(10,101,10) for y in range(10,101,10)],"dataset sample space x y vx vy")
