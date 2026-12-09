from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import kendalltau
from sklearn.metrics import roc_curve, roc_auc_score

ROOT = Path('/data/upadhyayullava/evo2')
SNV_FILE = ROOT / 'evo2_results/all_scores/evo2_complete_scores.csv'
MASTER_FILE = ROOT / 'team_data/variants_alphagenome_with_CADD_with_AVI.tsv'
OUT = ROOT / 'evo2_results/plots/snv/metrics_v2'
OUT.mkdir(parents=True, exist_ok=True)
COLORS = {'Baseline':'#454545','Mammals':'#6366F1','Primates':'#F0523A','Apes':'#00C99A','Great Apes':'#A855F7'}
GROUPS = list(COLORS)
KEYS = ['Chromosome','Position','Ref','Alt']
plt.rcParams.update({'figure.facecolor':'white','axes.facecolor':'#E5ECF6','axes.grid':True,'grid.color':'white','grid.linewidth':1.1,'axes.spines.top':False,'axes.spines.right':False,'font.size':11})

def normalize_keys(x):
    x=x.copy()
    for c in KEYS:
        if c not in x.columns: raise ValueError(f'Missing {c}; columns: {x.columns.tolist()}')
    x['Chromosome']=x['Chromosome'].astype(str).str.strip().str.replace(r'^chr','',regex=True,case=False).str.upper()
    x['Position']=pd.to_numeric(x['Position'],errors='coerce')
    for c in ('Ref','Alt'): x[c]=x[c].astype(str).str.strip().str.upper()
    return x

def norm_group(s):
    return (s.astype('string').fillna('').str.strip().str.lower()
            .str.replace(r'[_\-]+',' ',regex=True).str.replace(r'\s+',' ',regex=True))

def group_data(x,name):
    return x if name=='Baseline' else x[x['clade_clean']==name.lower()]

def save(fig,filename):
    fig.savefig(OUT/filename,dpi=300,bbox_inches='tight')
    plt.close(fig)
    print('Saved:',filename)

def roc(ax,x,label,color,linestyle='-'):
    x=x[['score','significant','P-Value']].dropna(subset=['score','P-Value'])
    if len(x)<3 or x['significant'].nunique()<2 or x['score'].nunique()<2:
        print(f'ROC unavailable: {label} (n={len(x)}, classes={x.significant.nunique()})')
        return None
    fpr,tpr,_=roc_curve(x['significant'],x['score'])
    auc=roc_auc_score(x['significant'],x['score'])
    ax.plot(fpr,tpr,color=color,linestyle=linestyle,lw=2,label=f'{label} (AUC {auc:.3f}; n={len(x)})')
    return float(auc),len(x)

def format_roc(ax):
    ax.plot([0,1],[0,1],':',color='#888888',label='Chance')
    ax.set(xlim=(0,1),ylim=(0,1.02),xlabel='False positive rate',ylabel='True positive rate')

print('Loading input files...')
master=normalize_keys(pd.read_csv(MASTER_FILE,sep='\t',low_memory=False))
snv=normalize_keys(pd.read_csv(SNV_FILE,low_memory=False))
if 'Evo2_Mean' not in snv.columns:
    raise ValueError('Signed Evo2_Mean missing. Available columns: '+', '.join(snv.columns))
snv['score']=pd.to_numeric(snv['Evo2_Mean'],errors='coerce').abs()
scores=snv[KEYS+['score']].dropna(subset=KEYS)
conflict=scores.groupby(KEYS,dropna=False)['score'].nunique()
if (conflict>1).any(): raise ValueError('Conflicting Evo2 scores for the same SNV')
scores=scores.drop_duplicates(KEYS)
master=master.drop(columns=['score'],errors='ignore')
df=master.merge(scores,on=KEYS,how='left',validate='many_to_one')
df=df[(df['Ref'].str.len()==1)&(df['Alt'].str.len()==1)&(df['Ref']!='-')&(df['Alt']!='-')&(df['Ref']!=df['Alt'])].copy()
for c in ['Value','P-Value']:
    df[c]=pd.to_numeric(df[c],errors='coerce')
df['significant']=df['P-Value']<1e-5
df['effect_magnitude']=df['Value'].abs()
if 'conservation_level' not in df: raise ValueError('conservation_level column missing')
df['clade_clean']=norm_group(df['conservation_level'])
print('Raw conservation labels:',df['conservation_level'].value_counts(dropna=False).to_dict())
print('SNV MPRA observations:',len(df),'matched Evo2:',df.score.notna().sum())
if not df.score.notna().any(): raise ValueError('No Evo2 scores matched master SNVs')

summary=[]
for group in GROUPS:
    g=group_data(df,group)
    usable=g.dropna(subset=['score'])
    mpra=usable.dropna(subset=['Value'])
    rocdata=usable.dropna(subset=['P-Value'])
    summary.append({'Group':group,'SNV_MPRA_rows':len(g),'Evo2_scored_rows':len(usable),
                    'Unique_scored_SNVs':len(usable[KEYS].drop_duplicates()),
                    'Mean_abs_Evo2':usable.score.mean() if len(usable) else np.nan,
                    'Kendall_tau':kendalltau(mpra.score,mpra.effect_magnitude).statistic if len(mpra)>2 and mpra.score.nunique()>1 and mpra.effect_magnitude.nunique()>1 else np.nan,
                    'Significant':int(rocdata.significant.sum()),'Non_significant':int((~rocdata.significant).sum())})
summary_df=pd.DataFrame(summary)
summary_df.to_csv(OUT/'evo2_snv_group_summary.csv',index=False)
print('\nGROUP COUNTS AND METRICS\n',summary_df.to_string(index=False))

# ROC by conservation group
fig,ax=plt.subplots(figsize=(12,7))
roc_rows=[]
for group in GROUPS:
    g=group_data(df,group)
    result=roc(ax,g,group,COLORS[group])
    if result: roc_rows.append({'Panel':'Overall','Group':group,'AUC':result[0],'N':result[1]})
format_roc(ax)
ax.set_title(f'Evo2 ROC curves by evolutionary group (SNVs, n={len(df):,})')
ax.legend(loc='center left',bbox_to_anchor=(1.02,.5),frameon=False,fontsize=9)
save(fig,'01_evo2_roc_curves.png')

# Kendall tau: retain five groups, mark missing values
fig,ax=plt.subplots(figsize=(11,6))
vals=summary_df.Kendall_tau.to_numpy(dtype=float)
bars=ax.bar(GROUPS,np.nan_to_num(vals,nan=0),color=[COLORS[g] for g in GROUPS])
ax.axhline(0,color='#666666',lw=1)
for bar,v in zip(bars,vals):
    xpos=bar.get_x()+bar.get_width()/2
    if np.isfinite(v):
        ax.annotate(f'{v:.3f}',(xpos,v),xytext=(0,5 if v>=0 else -16),textcoords='offset points',ha='center',fontsize=10)
    else:
        ax.annotate('N/A',(xpos,0),xytext=(0,8),textcoords='offset points',ha='center',fontsize=10)
ax.set_ylabel("Kendall's tau vs |MPRA Value|")
ax.set_title("Evo2 Kendall's Tau by Evolutionary Group")
save(fig,'02_evo2_kendall_tau.png')

# Mean score: retain five groups, mark missing values
fig,ax=plt.subplots(figsize=(11,6))
vals=summary_df.Mean_abs_Evo2.to_numpy(dtype=float)
bars=ax.bar(GROUPS,np.nan_to_num(vals,nan=0),color=[COLORS[g] for g in GROUPS])
for bar,v in zip(bars,vals):
    xpos=bar.get_x()+bar.get_width()/2
    if np.isfinite(v):
        ax.annotate(f'{v:.3f}',(xpos,v),xytext=(0,5),textcoords='offset points',ha='center',fontsize=10)
    else:
        ax.annotate('N/A',(xpos,0),xytext=(0,8),textcoords='offset points',ha='center',fontsize=10)
ax.set_ylabel('Mean |Evo2 Alt-Ref score|')
ax.set_title('Mean Evo2 Score by Evolutionary Group')
save(fig,'03_evo2_mean_score.png')

# TE vs Non-TE ROC, matching team panel layout
if 'te_status' in df:
    df['TE_Group']=np.where(df.te_status.astype(str).str.strip().str.upper().eq('TE'),'TE','Non-TE')
    fig,axes=plt.subplots(1,2,figsize=(17,6),sharex=True,sharey=True)
    for ax,te in zip(axes,['TE','Non-TE']):
        g=df[df.TE_Group==te]
        for group in GROUPS:
            result=roc(ax,group_data(g,group),group,COLORS[group])
            if result: roc_rows.append({'Panel':te,'Group':group,'AUC':result[0],'N':result[1]})
        format_roc(ax)
        ax.set_title(f'{te} (n={len(g):,})')
        ax.legend(fontsize=8,loc='lower right')
    fig.suptitle('Evo2 ROC: TE vs Non-TE (SNVs)')
    save(fig,'04_evo2_te_vs_non_te.png')
else: print('Skipping TE plots: te_status missing')

# Individual gene-element ROC panels
if 'Element' in df:
    genes=['BCL11A','IRF4','SORT1']
    fig,axes=plt.subplots(2,2,figsize=(16,11))
    for ax,gene in zip(axes.flat,genes):
        g=df[df.Element.astype(str).str.contains(gene,case=False,na=False,regex=False)]
        for group in GROUPS:
            result=roc(ax,group_data(g,group),group,COLORS[group])
            if result: roc_rows.append({'Panel':gene,'Group':group,'AUC':result[0],'N':result[1]})
        format_roc(ax)
        ax.set_title(f'{gene} (n={len(g):,})')
        ax.legend(fontsize=8,loc='lower right')
    axes.flat[-1].axis('off')
    fig.suptitle('Evo2 ROC Curves by Gene Element (SNVs)')
    save(fig,'05_evo2_gene_elements.png')
else: print('Skipping gene-element plots: Element missing')
pd.DataFrame(roc_rows,columns=['Panel','Group','AUC','N']).to_csv(OUT/'evo2_snv_roc_auc.csv',index=False)
print('\nFinished. Figures and summary CSVs:',OUT)
