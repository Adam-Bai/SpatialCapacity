"""Synthetic fixture ONLY; no biological or experimental claims."""
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
P=Path(__file__).resolve().parents[1]/'source_data'/'demo'; P.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(27)
methods=['GraphST','STAGATE','Fixed','SpatialCapacity']; domains=[f'D{i:02d}' for i in range(1,21)]
rows=[]; spots=[]; preds=[]; embeds=[]
for ds,k in [('Demo20',20),('Demo52',52)]:
 for s in range(3):
  sample=f'{ds}_{s+1}'; n=900; x=rng.uniform(0,1,n); y=rng.uniform(0,1,n)
  centers=rng.uniform(0,1,(k,2)); lab=((np.c_[x,y][:,None,:]-centers)**2).sum(2).argmin(1); ref=np.array([f'D{i+1:02d}' for i in lab]); cap=np.clip(np.rint(12+20*x+7*rng.normal(size=n)),4,64).astype(int)
  for i in range(n):
   key=f'{sample}_{i:04d}'; spots.append([ds,sample,key,x[i],y[i],ref[i],cap[i],rng.poisson(7000+50*cap[i]),rng.uniform(),rng.uniform(),rng.uniform(),rng.uniform()]); embeds.append([ds,sample,key,centers[lab[i],0]*10+rng.normal(0,.3),centers[lab[i],1]*10+rng.normal(0,.3),ref[i]])
  for method,err in zip(methods,[.25,.20,.17,.12]):
   for seed in range(3):
    pred=lab.copy(); mask=rng.random(n)<err; pred[mask]=rng.integers(k,size=mask.sum()); pp=np.array([f'D{i+1:02d}' for i in pred]); rows.append([ds,sample,method,seed,adjusted_rand_score(ref,pp),normalized_mutual_info_score(ref,pp),rng.uniform(10,100),rng.uniform(1,8),float(cap.mean()) if method=='SpatialCapacity' else 32])
    if seed==0:
     preds.extend([ds,sample,f'{sample}_{i:04d}',method,seed,pp[i]] for i in range(n))
pd.DataFrame(rows,columns='dataset sample method seed ARI NMI seconds memory_gb mean_dim'.split()).to_csv(P/'metrics.csv',index=False)
pd.DataFrame(spots,columns='dataset sample spot_id x y reference capacity umi entropy RNA Histology Spatial'.split()).to_csv(P/'spots.csv',index=False)
pd.DataFrame(preds,columns='dataset sample spot_id method seed cluster'.split()).to_csv(P/'predictions.csv',index=False)
pd.DataFrame(embeds,columns='dataset sample spot_id UMAP1 UMAP2 reference'.split()).to_csv(P/'embedding.csv',index=False)
rows=[]
for ds in ['Demo20','Demo52']:
 for s in range(3):
  for dim in [8,16,32,64,128,256]:
   for arm in ['Fixed','SpatialCapacity']:
    rows.append([ds,f'{ds}_{s+1}',arm,dim,.35+.21*(1-np.exp(-dim/30))+.04*(arm=='SpatialCapacity')+rng.normal(0,.02),dim*.3+rng.uniform(0,2)])
pd.DataFrame(rows,columns='dataset sample arm budget ARI seconds'.split()).to_csv(P/'budget.csv',index=False)
rows=[]
for ds in ['Demo20','Demo52']:
 for s in range(3):
  for arm in ['Full','No RNA','No Histology','No Spatial','Fixed capacity']:
   rows.append([ds,f'{ds}_{s+1}',arm,rng.normal(.65 if arm=='Full' else .53,.03)])
pd.DataFrame(rows,columns='dataset sample arm ARI'.split()).to_csv(P/'ablation.csv',index=False)
rows=[]
for d in domains:
 for g in range(15): rows.append([d,f'Gene{g+1:02d}',rng.uniform(0,3),rng.uniform(0,1)])
pd.DataFrame(rows,columns='domain gene mean_expression fraction'.split()).to_csv(P/'markers.csv',index=False)
pd.DataFrame({'gene':[f'Gene{i:03d}' for i in range(100)],'log2FC':rng.normal(0,1.5,100),'padj':rng.uniform(.00001,1,100)}).to_csv(P/'de.csv',index=False)
pd.DataFrame({'term':[f'Synthetic term {i+1}' for i in range(12)],'gene_ratio':rng.uniform(.05,.5,12),'count':rng.integers(5,50,12),'padj':rng.uniform(.0001,.05,12)}).to_csv(P/'enrichment.csv',index=False)
print(P)
# Additional synthetic fixtures for optional R plots.
pd.DataFrame({'reference':['D01','D01','D02','D02','D03'],'predicted':['P01','P02','P02','P03','P03'],'count':[80,12,66,9,43]}).to_csv(P/'transitions.csv',index=False)
pd.DataFrame([(f'Gene{i:02}',f'Set{j}') for j in range(1,5) for i in range(j,18+j) if (i+j)%3],columns=['gene','set']).to_csv(P/'gene_sets.csv',index=False)
