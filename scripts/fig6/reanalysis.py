import zipfile,re,numpy as np,pandas as pd
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
from sklearn.metrics import roc_curve
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
repo_root = Path(__file__).resolve().parents[2]
out = repo_root / 'results' / 'fig6' / 'statistical_revision_rerun'
out.mkdir(parents=True, exist_ok=True)
genes = ['MMP7', 'ODC1', 'SAE1']
# Author-supplied pairing labels are retained, not independently verified here.
d = pd.read_csv(repo_root / 'data' / 'fig6' / 'sample_expression_pair_audit.tsv', sep='\t')
assert set(['sample', 'cohort', 'group', 'pair'] + genes).issubset(d.columns)
assert d.groupby(['cohort','pair','group']).size().eq(1).all()
assert d.groupby(['cohort','pair']).size().eq(2).all()
assert set(d.group) == {'Control','Treat'}
d.to_csv(out/'sample_expression_pair_audit.tsv',sep='\t',index=False)
train=d[d.cohort!='GSE44076']; directions={g: 1 if train[train.group=='Treat'][g].median()>train[train.group=='Control'][g].median() else -1 for g in genes}; rng=np.random.default_rng(20261202)
rows=[]
for name,sub in [('GSE142279',d[d.cohort=='GSE142279']),('GSE74602',d[d.cohort=='GSE74602']),('GSE44076',d[d.cohort=='GSE44076']),('Pooled training',train)]:
 for g in genes:
  p=sub.pivot(index='pair',columns='group',values=g); a=p.Control.to_numpy(); b=p.Treat.to_numpy(); n=len(p); diff=b-a; direction=directions[g]; mat=(direction*b[:,None]>direction*a[None,:]).astype(float)+0.5*(direction*b[:,None]==direction*a[None,:]); auc=mat.mean(); B=5000
  if name=='Pooled training':
   inds=[np.flatnonzero(p.index.str.startswith(co)) for co in ['GSE142279','GSE74602']]; idx=np.concatenate([rng.choice(k,(B,len(k)),replace=True) for k in inds],axis=1)
  else: idx=rng.integers(0,n,(B,n))
  weights=np.zeros((B,n)); np.add.at(weights,(np.arange(B)[:,None],idx),1); ba=np.sum((weights@mat)*weights,axis=1)/n**2; bd=np.median(diff[idx],axis=1); ci=np.quantile(ba,[.025,.975]); di=np.quantile(bd,[.025,.975]); w=wilcoxon(diff,alternative='two-sided',method='auto'); rows.append(dict(cohort=name,gene=g,n_pairs=n,direction='higher' if direction==1 else 'lower',normal_median=np.median(a),tumor_median=np.median(b),median_paired_difference=np.median(diff),effect_ci_low=di[0],effect_ci_high=di[1],AUC=auc,AUC_ci_low=ci[0],AUC_ci_high=ci[1],P=w.pvalue))
r=pd.DataFrame(rows);r['BH_FDR_12']=multipletests(r.P,method='fdr_bh')[1];r.to_csv(out/'single_gene_statistics.tsv',sep='\t',index=False,float_format='%.8g');print(r.to_string(index=False))
# Six panels, each dataset expression (top), ROC bottom. Distinct units shown by cohort; no fabricated data.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False}); fig,ax=plt.subplots(2,3,figsize=(12.5,7.2),layout='constrained'); cols=['#28669A','#D47745','#328571']; cohs=['GSE142279','GSE74602','GSE44076'];
for j,co in enumerate(cohs):
 sub=d[d.cohort==co]; s=r[r.cohort==co]; a=ax[0,j]; n=int(s.n_pairs.iloc[0]); a.set_title(f'{co}  |  {n} matched pairs',fontsize=11,fontweight='bold',pad=21); a.set_ylabel('Expression (processed units)' if j==0 else 'Expression'); a.set_xticks([1,2,3],genes); a.text(-.13,1.08,chr(65+j),transform=a.transAxes,fontsize=15,fontweight='bold');
 for i,g in enumerate(genes,1):
  p=sub.pivot(index='pair',columns='group',values=g); x=p.Control.to_numpy(); y=p.Treat.to_numpy();
  for k,v in enumerate([x,y]):
   pos=i+(-.17 if k==0 else .17); color=['#477DAE','#D47745'][k]; bp=a.boxplot(v,positions=[pos],widths=.25,patch_artist=True,showfliers=False,manage_ticks=False,medianprops={'color':'#252525'},boxprops={'facecolor':color,'alpha':.6,'edgecolor':color},whiskerprops={'color':color},capprops={'color':color}); jitter=np.random.default_rng(100+i+k).uniform(-.085,.085,len(v)); a.scatter(pos+jitter,v,s=5,c=color,alpha=.42,linewidths=0)
  q=s.loc[s.gene==g,'BH_FDR_12'].iloc[0]; a.text(i,1.01,f'q={q:.1e}',transform=a.get_xaxis_transform(),ha='center',fontsize=8)
 a.set_xticks([1,2,3],genes);a.set_xlim(.55,3.45);a.margins(y=.1);a.scatter([],[],color='#477DAE',label='Non-tumor');a.scatter([],[],color='#D47745',label='Tumor');a.legend(loc='lower right',fontsize=7,frameon=False)
 b=ax[1,j]; b.text(-.13,1.04,chr(68+j),transform=b.transAxes,fontsize=15,fontweight='bold'); b.set_title('Single-gene descriptive ROC',fontsize=10);b.plot([0,1],[0,1],'--',color='#aaa',lw=.8)
 for g,c in zip(genes,cols):
  scores=sub[g]*directions[g]; fpr,tpr,_=roc_curve(sub.group.eq('Treat'),scores); t=s[s.gene==g].iloc[0]; b.plot(fpr,tpr,color=c,lw=1.6,label=f'{g}: {t.AUC:.3f} [{t.AUC_ci_low:.3f}, {t.AUC_ci_high:.3f}]')
 b.set(xlabel='1 - Specificity',ylabel='Sensitivity',xlim=(-.015,1.015),ylim=(-.015,1.015));b.set_aspect('equal');b.legend(loc='lower right',fontsize=7,frameon=False)
fig.suptitle('Exploratory tissue discrimination | Pair identifiers pending full GEO verification',fontsize=10,color='#555555');fig.savefig(out/'Figure6_provisional.pdf',bbox_inches='tight');fig.savefig(out/'Figure6_provisional.png',dpi=200,bbox_inches='tight')
