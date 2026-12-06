"""Plot observed input tables; no training, label-dependent selection or synthetic fallback."""
import argparse,json,os,re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import confusion_matrix
from matplotlib.colors import Normalize
ROOT=Path(__file__).resolve().parents[1]
CFG=json.loads((ROOT/'config/palette.json').read_text()); COLORS=CFG['model']
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':7,'axes.labelsize':7,'axes.titlesize':8,'axes.linewidth':.65,'axes.spines.top':False,'axes.spines.right':False,'xtick.labelsize':6,'ytick.labelsize':6,'legend.fontsize':6,'legend.frameon':False,'pdf.fonttype':42,'svg.fonttype':'none','figure.facecolor':'white','savefig.facecolor':'white','savefig.dpi':600})
A=argparse.ArgumentParser(); A.add_argument('--input',required=True,type=Path); A.add_argument('--output',required=True,type=Path); A.add_argument('--demo',action='store_true'); A.add_argument('--formats',default='pdf,svg,png'); A.add_argument('--seed',type=int,default=0); args=A.parse_args(); args.output.mkdir(parents=True,exist_ok=True)
if args.input.resolve()==(ROOT/'source_data/demo').resolve() and not args.demo: A.error('Synthetic input requires --demo')
formats=args.formats.split(','); produced=[]; skipped=[]
def read(name,cols):
 p=args.input/(name+'.csv')
 if not p.exists(): skipped.append(name+': missing file'); return None
 d=pd.read_csv(p,dtype={'spot_id':str,'cluster':str,'reference':str}); miss=set(cols)-set(d.columns)
 if miss: raise ValueError(f'{p}: missing columns {sorted(miss)}')
 if d.empty: raise ValueError(f'{p}: empty')
 return d

def save(fig,name):
 if args.demo: fig.text(.99,.005,'SYNTHETIC DEMO — NOT RESULTS',ha='right',fontsize=5,color='#777777')
 for ext in formats: fig.savefig(args.output/f'{name}.{ext}',bbox_inches='tight',dpi=600 if ext in ['png','tiff'] else None)
 plt.close(fig); produced.append(name)
def new(w=3.5,h=2.6): return plt.subplots(figsize=(w,h),layout='constrained')
def safe(x): return re.sub(r'[^A-Za-z0-9_.-]','_',str(x))
def palette(labels):
 labels=sorted(map(str,set(labels))); n=len(labels)
 if n<=20: cs=CFG['categorical20'][:n]
 else:
  try:
   import glasbey
   cs=glasbey.create_palette(palette_size=n)
  except ImportError:
   # Deterministic maximin in CIELAB; no claim of colorblind safety.
   from matplotlib.colors import hsv_to_rgb,to_hex
   h=np.arange(720)/720; cand=np.concatenate([hsv_to_rgb(np.c_[h,np.full(720,s),np.full(720,v)]) for s,v in [(.65,.85),(.9,.55),(.45,.95),(.9,.95)]])
   from scipy.spatial.distance import cdist
   rgb=cand; lin=np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4); xyz=lin@np.array([[.4124564,.2126729,.0193339],[.3575761,.7151522,.1191920],[.1804375,.0721750,.9503041]])/np.array([.95047,1,1.08883]); f=np.where(xyz>.008856,np.cbrt(xyz),7.787*xyz+16/116); lab=np.c_[116*f[:,1]-16,500*(f[:,0]-f[:,1]),200*(f[:,1]-f[:,2])]; ix=[int(np.argmax(lab[:,1]))]; dist=cdist(lab,lab[ix]).ravel()
   for _ in range(n-1): ix.append(int(dist.argmax())); dist=np.minimum(dist,cdist(lab,lab[ix[-1:]]).ravel())
   cs=[to_hex(rgb[i]) for i in ix]
 return dict(zip(labels,cs))
def catplot(ax,d,col,cmap):
 for v,g in d.groupby(col,sort=False): ax.scatter(g.x,g.y,s=4,c=cmap.get(str(v),'#BDBDBD'),linewidths=0,rasterized=True)
 ax.set_aspect('equal'); ax.invert_yaxis(); ax.axis('off')
def align_labels(ref,pred):
 # Hungarian matching for DISPLAY and class-wise evaluation ONLY; never used in training.
 a=sorted(ref.unique()); b=sorted(pred.unique()); tab=pd.crosstab(ref,pred).reindex(index=a,columns=b,fill_value=0); i,j=linear_sum_assignment(-tab.to_numpy()); mapping={b[y]:a[x] for x,y in zip(i,j)}; return pred.map(lambda z:mapping.get(z,'unmatched:'+str(z)))
M=read('metrics','dataset sample method seed ARI NMI'.split())
if M is not None:
 if M.duplicated(['dataset','sample','method','seed']).any(): raise ValueError('metrics: duplicate run keys')
 # Collapse seed replicates; plot slice-level observations, not pseudo-independent seeds.
 S=M.groupby(['dataset','sample','method'],as_index=False).mean(numeric_only=True); methods=sorted(S.method.unique(),key=lambda x:(x=='SpatialCapacity',x))
 for metric in ['ARI','NMI']:
  fig,ax=new(4.6,2.8); groups=[S.loc[S.method==m,metric].dropna() for m in methods]; bp=ax.boxplot(groups,patch_artist=True,showfliers=False); rng=np.random.default_rng(42)
  for i,(m,g,patch) in enumerate(zip(methods,groups,bp['boxes']),1): patch.set_facecolor(COLORS.get(m,'#C3C8CF')); patch.set_alpha(.65); ax.scatter(i+rng.uniform(-.12,.12,len(g)),g,s=10,c='#30343B',alpha=.7,linewidths=0)
  ax.set_xticks(range(1,len(methods)+1),methods,rotation=35,ha='right'); ax.set_ylabel(metric); save(fig,'benchmark_'+metric)
  H=S.groupby(['dataset','method'])[metric].mean().unstack().reindex(columns=methods); fig,ax=new(4.6,2.3); im=ax.imshow(H,cmap='viridis',aspect='auto'); ax.set_xticks(range(len(H.columns)),H.columns,rotation=35,ha='right'); ax.set_yticks(range(len(H)),H.index)
  for i in range(len(H)):
   for j in range(len(H.columns)):
    if pd.notna(H.iloc[i,j]): ax.text(j,i,f'{H.iloc[i,j]:.3f}',ha='center',va='center',fontsize=6,color='white' if im.norm(H.iloc[i,j])<.55 else 'black')
  fig.colorbar(im,ax=ax,label=metric); save(fig,'heatmap_'+metric)
  if 'SpatialCapacity' in methods and 'Fixed' in methods:
   P=S.pivot(index=['dataset','sample'],columns='method',values=metric).dropna(subset=['Fixed','SpatialCapacity']); fig,ax=new();
   for _,r in P.iterrows(): ax.plot([0,1],[r.Fixed,r.SpatialCapacity],c='#A6ADB4',alpha=.7,marker='o',ms=3)
   ax.set_xticks([0,1],['Fixed','SpatialCapacity']); ax.set_ylabel(metric); save(fig,'paired_'+metric)
 if 'seconds' in S:
  fig,ax=new(); T=S.groupby('method')[['seconds','ARI']].mean();
  for m,r in T.iterrows(): ax.scatter(r.seconds,r.ARI,c=COLORS.get(m,'#A6ADB4'),s=24); ax.annotate(m,(r.seconds,r.ARI),xytext=(3,3),textcoords='offset points',fontsize=6)
  ax.set(xlabel='Runtime (s)',ylabel='ARI'); save(fig,'runtime_accuracy')
 fig,ax=new(); G=M.groupby(['dataset','sample','method']).ARI.std().dropna().reset_index();
 if len(G):
  ax.boxplot([G.loc[G.method==m,'ARI'] for m in methods]); ax.set_xticks(range(1,len(methods)+1),methods,rotation=35,ha='right'); ax.set_ylabel('Within-slice seed SD (ARI)'); save(fig,'seed_stability')
 else: plt.close(fig)
B=read('budget','dataset sample arm budget ARI'.split())
if B is not None:
 for ds,g in B.groupby('dataset'):
  fig,ax=new();
  for arm,t in g.groupby('arm'):
   h=t.groupby(['sample','budget'],as_index=False).ARI.mean().groupby('budget').ARI.agg(['mean','std']); xx=h.index.to_numpy(float); yy=h['mean'].to_numpy(float); sd=h['std'].fillna(0).to_numpy(float); c=COLORS.get(arm,'#8172B3'); ax.plot(xx,yy,marker='o',ms=3,label=arm,c=c); ax.fill_between(xx,yy-sd,yy+sd,color=c,alpha=.15)
  ax.set(xlabel='Dimension budget',ylabel='ARI',xscale='log'); ax.legend(); save(fig,'capacity_curve_'+safe(ds))
  if 'seconds' in g:
   fig,ax=new();
   for arm,t in g.groupby('arm'):
    h=t.groupby('budget')[['seconds','ARI']].mean().sort_values('seconds'); ax.scatter(h.seconds,h.ARI,label=arm,c=COLORS.get(arm,'#8172B3'),s=18)
   ax.set(xlabel='Runtime (s)',ylabel='ARI'); ax.legend(); save(fig,'budget_tradeoff_'+safe(ds))
D=read('ablation','dataset sample arm ARI'.split())
if D is not None:
 for ds,g in D.groupby('dataset'):
  h=g.groupby(['sample','arm'],as_index=False).ARI.mean(); arms=h.groupby('arm').ARI.mean().sort_values().index; fig,ax=new(4,3); rng=np.random.default_rng(5)
  for i,arm in enumerate(arms):
   v=h.loc[h.arm==arm,'ARI']; ax.barh(i,v.mean(),color=COLORS['SpatialCapacity'] if arm=='Full' else '#B5BDC5',alpha=.75); ax.scatter(v,i+rng.uniform(-.12,.12,len(v)),c='#30343B',s=9)
  ax.set_yticks(range(len(arms)),arms); ax.set_xlabel('ARI'); save(fig,'ablation_'+safe(ds))
S=read('spots','dataset sample spot_id x y reference capacity'.split()); P=read('predictions','dataset sample spot_id method seed cluster'.split()); E=read('embedding','dataset sample spot_id UMAP1 UMAP2 reference'.split())
if S is not None:
 if S.duplicated(['dataset','sample','spot_id']).any(): raise ValueError('spots duplicate IDs')
 for ds,ss in S.groupby('dataset'):
  cmap=palette(ss.reference.dropna()); (args.output/f'palette_{safe(ds)}.json').write_text(json.dumps(cmap,indent=2));
  fig,ax=new(5,max(1.5,len(cmap)/24)); ax.axis('off'); handles=[plt.Line2D([],[],marker='o',linestyle='none',markerfacecolor=c,markeredgecolor='none',markersize=5,label=l) for l,c in cmap.items()]; ax.legend(handles=handles,loc='center',ncol=min(4,max(1,len(cmap)//7)),fontsize=5,frameon=False); save(fig,'domain_legend_'+safe(ds))
  for sample,g in ss.groupby('sample'):
   suffix=safe(ds)+'__'+safe(sample); fig,ax=new(); catplot(ax,g,'reference',cmap); ax.set_title('Reference'); save(fig,'reference_'+suffix)
   for col in ['capacity','entropy','umi','RNA','Histology','Spatial']:
    if col not in g: continue
    fig,ax=new(); low,high=ss[col].min(),ss[col].max(); im=ax.scatter(g.x,g.y,c=g[col],s=5,cmap='viridis',vmin=low,vmax=high,linewidths=0,rasterized=True); ax.set_aspect('equal'); ax.invert_yaxis(); ax.axis('off'); fig.colorbar(im,ax=ax,label=col); save(fig,col+'_map_'+suffix)
   if P is not None:
    z=P[(P.dataset==ds)&(P['sample']==sample)&(P.seed==args.seed)]; methods=sorted(z.method.unique());
    if methods:
     fig,axs=plt.subplots(1,len(methods)+1,figsize=(1.8*(len(methods)+1),2),layout='constrained'); catplot(axs[0],g,'reference',cmap); axs[0].set_title('Reference')
     for ax,m in zip(axs[1:],methods):
      q=g.merge(z[z.method==m][['spot_id','cluster']],on='spot_id',how='left',validate='one_to_one'); valid=q.reference.notna()&q.cluster.notna(); q=q[valid].copy();
      if q.empty: raise ValueError(f'No matched reference spots: {ds}/{sample}/{m}')
      if valid.sum()!=g.reference.notna().sum(): raise ValueError(f'Incomplete prediction coverage: {ds}/{sample}/{m}')
      q['aligned']=align_labels(q.reference,q.cluster); catplot(ax,q,'aligned',cmap); ax.set_title(m)
      ax.set_xlim(axs[0].get_xlim()); ax.set_ylim(axs[0].get_ylim())
      # per-domain recall and confusion after 1:1 label matching, evaluation only
      labels=sorted(q.reference.unique()); tab=pd.crosstab(q.reference,q.aligned); counts=q.reference.value_counts(); recall=pd.Series({l:tab.loc[l,l]/counts[l] if l in tab.columns else 0 for l in labels}); out=pd.DataFrame({'domain':labels,'n':[counts[l] for l in labels],'recall':recall.reindex(labels).values}); out.to_csv(args.output/f'recall_{suffix}_{safe(m)}.csv',index=False)
      if m=='SpatialCapacity':
       f,a=new(); q['error']=np.where(q.reference==q.aligned,'Matched','Mismatch'); catplot(a,q,'error',{'Matched':'#D5DAE0','Mismatch':'#D55E00'}); a.set_title('Matched-label error map'); save(f,'error_map_'+suffix)
       f,a=new(4,3); a.scatter(out.n,out.recall,s=13,c=COLORS['SpatialCapacity']); a.set(xscale='log',xlabel='Reference domain size',ylabel='Matched recall',ylim=(-.04,1.04)); save(f,'rare_recall_'+suffix)
       f,a=new(4.7,4); mat=tab.div(tab.sum(axis=1),axis=0); im=a.imshow(mat,vmin=0,vmax=1,cmap='Blues',aspect='auto'); a.set(xlabel='Aligned predicted domain',ylabel='Reference domain'); f.colorbar(im,ax=a,label='Row fraction'); save(f,'confusion_'+suffix)
     save(fig,'spatial_comparison_'+suffix)
   fig,ax=new(5,2.6); cats=sorted(g.reference.dropna().unique()); v=[g.loc[g.reference==c,'capacity'].dropna() for c in cats]; ax.boxplot(v,showfliers=False); ax.set_xticks(range(1,len(cats)+1),cats,rotation=90,fontsize=4 if len(cats)>25 else 6); ax.set_ylabel('Allocated dimension'); save(fig,'domain_capacity_'+suffix)
   if 'entropy' in g:
    fig,ax=new(); im=ax.hexbin(g.entropy,g.capacity,gridsize=25,mincnt=1,cmap='viridis'); fig.colorbar(im,ax=ax,label='Spots'); ax.set(xlabel='Entropy',ylabel='Allocated dimension'); save(fig,'capacity_entropy_'+suffix)
  if E is not None:
   for sample,g in E[E.dataset==ds].groupby('sample'):
    fig,ax=new();
    for label,t in g.groupby('reference'): ax.scatter(t.UMAP1,t.UMAP2,c=cmap.get(str(label),'#BDBDBD'),s=4,linewidths=0,rasterized=True)
    ax.set(xlabel='UMAP 1',ylabel='UMAP 2'); save(fig,'embedding_'+safe(ds)+'__'+safe(sample))
(args.output/'python_manifest.json').write_text(json.dumps({'demo':args.demo,'produced':produced,'skipped':skipped,'seed_for_spatial':args.seed},indent=2)); print(f'Python: {len(produced)} panels; {len(skipped)} missing optional tables')
