#!/usr/bin/env python3
"""Evo2 exploratory/metrics and cross-model comparison, no synthetic scores."""
import argparse
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import kendalltau
from sklearn.metrics import roc_curve, roc_auc_score

ROOT=Path('/data/upadhyayullava/evo2')
KEY=['Chromosome','Position','Ref','Alt']
GROUPS=['Baseline','Mammals','Primates','Apes','Great Apes']
COLORS=dict(zip(GROUPS,['#454545','#6366F1','#F0523A','#00C99A','#A855F7']))
plt.rcParams.update({'figure.facecolor':'white','axes.facecolor':'#E5ECF6','axes.grid':True,'grid.color':'white','axes.spines.top':False,'axes.spines.right':False,'font.size':10})

def read(path):
    return pd.read_csv(path,sep='\t' if path.suffix.lower()=='.tsv' else ',',low_memory=False)

def normalize(df):
    df=df.copy()
    for c in KEY:
        if c not in df: raise ValueError(f'Missing {c}; available: {list(df.columns)}')
    df['Chromosome']=df.Chromosome.astype(str).str.strip().str.replace(r'^chr','',regex=True,case=False).str.upper()
    df['Position']=pd.to_numeric(df.Position,errors='coerce')
    for c in ('Ref','Alt'): df[c]=df[c].astype(str).str.strip().str.upper()
    return df

def clades(df):
    if 'conservation_level' not in df: raise ValueError('Missing conservation_level')
    return df.conservation_level.astype('string').fillna('').str.strip().str.lower().str.replace(r'[_-]+',' ',regex=True).str.replace(r'\s+',' ',regex=True)

def prepare_master(root):
    path=root/'team_data/variants_alphagenome_with_CADD_with_AVI.tsv'
    if not path.exists(): raise FileNotFoundError(path)
    df=normalize(read(path))
    for c in ('Value','P-Value'):
        if c not in df: raise ValueError(f'Missing MPRA {c}')
        df[c]=pd.to_numeric(df[c],errors='coerce')
    df['clade']=clades(df)
    df['significant']=df['P-Value']<1e-5
    df['effect']=df.Value.abs()
    df['variant_type']=np.where(df.Ref.str.len().eq(1)&df.Alt.str.len().eq(1)&df.Ref.ne('-')&df.Alt.ne('-')&df.Ref.ne(df.Alt),'SNV',
        np.where((df.Ref.str.len().eq(1)&df.Alt.isin(['-','']))|(df.Ref.str.len().eq(2)&df.Alt.str.len().eq(1)),'Deletion','Other'))
    return df

def group(df,name): return df if name=='Baseline' else df[df.clade.eq(name.lower())]

def save(fig,path):
    path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path,dpi=220,bbox_inches='tight'); plt.close(fig); print('Saved',path)

def find_deletion_file(root,override):
    if override: return Path(override)
    candidates=[root/'results/evo2_deletions_8bp_checkpoint.csv',root/'evo2_results/deletions/evo2_deletions_8bp_checkpoint.csv']
    return next((p for p in candidates if p.exists()),None)

def deletion_scores(root,override):
    path=find_deletion_file(root,override)
    if path is None: raise FileNotFoundError('No deletion checkpoint found; use --deletion-file')
    d=read(path)
    print('Deletion file:',path,'columns:',list(d.columns))
    score_col=next((c for c in ['Evo2_Deletion_8bp_Mean','Evo2_Mean','score','Score'] if c in d),None)
    if score_col is None: raise ValueError('Deletion score column unknown; inspect printed columns and update score_col')
    d['score']=pd.to_numeric(d[score_col],errors='coerce').abs()
    if all(c in d for c in KEY):
        d=normalize(d)
        keys=KEY
    elif 'Variant_ID' in d:
        # Match only exact IDs present in both datasets, never positional alignment.
        d['Variant_ID']=d.Variant_ID.astype(str).str.strip()
        keys=['Variant_ID']
    else:
        raise ValueError('Deletion checkpoint lacks variant coordinates and Variant_ID; cannot safely match to MPRA')
    return d[keys+['score']],keys

def snv_scores(root):
    path=root/'evo2_results/all_scores/evo2_complete_scores.csv'
    d=normalize(read(path))
    if 'Evo2_Mean' not in d: raise ValueError('Evo2_Mean missing from SNV score file')
    d['score']=pd.to_numeric(d.Evo2_Mean,errors='coerce').abs()
    return d[KEY+['score']],KEY

def merge_scores(master,scores,keys,variant_type):
    subset=master[master.variant_type.eq(variant_type)].copy()
    if any(c not in subset for c in keys):
        raise ValueError(f'Master lacks {keys} required to match {variant_type} scores; columns: {list(subset.columns)}')
    scores=scores.dropna(subset=keys)
    n=scores.groupby(keys,dropna=False)['score'].nunique()
    if (n>1).any(): raise ValueError(f'Conflicting scores for {int((n>1).sum())} {variant_type} variants')
    scores=scores.drop_duplicates(keys)
    subset=subset.drop(columns=['score'],errors='ignore').merge(scores,on=keys,how='left',validate='many_to_one')
    print(variant_type,'MPRA rows',len(subset),'scored rows',subset.score.notna().sum(),'unique scored',subset.loc[subset.score.notna(),keys].drop_duplicates().shape[0])
    return subset

def roc(ax,df,label,color,ls='-'):
    x=df.dropna(subset=['score','P-Value'])
    if len(x)<3 or x.significant.nunique()<2 or x.score.nunique()<2:
        print(f'ROC N/A: {label}, n={len(x)}, classes={x.significant.nunique()}'); return np.nan,len(x)
    auc=roc_auc_score(x.significant,x.score)
    fpr,tpr,_=roc_curve(x.significant,x.score)
    ax.plot(fpr,tpr,color=color,ls=ls,lw=2,label=f'{label} (AUC {auc:.3f}, n={len(x)})')
    return float(auc),len(x)

def format_roc(ax):
    ax.plot([0,1],[0,1],':',color='gray'); ax.set(xlim=(0,1),ylim=(0,1.02),xlabel='False positive rate',ylabel='True positive rate')

def stats(df,model,variant):
    rows=[]
    for g in GROUPS:
        x=group(df,g).dropna(subset=['score'])
        t=x.dropna(subset=['effect'])
        tau=kendalltau(t.score,t.effect).statistic if len(t)>2 and t.score.nunique()>1 and t.effect.nunique()>1 else np.nan
        r=x.dropna(subset=['P-Value'])
        auc=roc_auc_score(r.significant,r.score) if len(r)>2 and r.significant.nunique()==2 and r.score.nunique()>1 else np.nan
        rows.append(dict(Model=model,Variant=variant,Group=g,N=len(x),Mean_abs_score=x.score.mean(),Kendall_tau=tau,AUC=auc,Significant=int(r.significant.sum()),Non_significant=int((~r.significant).sum())))
    return pd.DataFrame(rows)

def exploratory(df,out,variant):
    x=df.dropna(subset=['score'])
    if x.empty: print('No scored rows for exploratory',variant); return
    fig,ax=plt.subplots(figsize=(9,5)); ax.hist(x.score,bins=60,color='#6366F1'); ax.set(xlabel=f'Absolute Evo2 {variant} score',ylabel='MPRA observations',title=f'Evo2 {variant}: score distribution'); save(fig,out/'01_score_distribution.png')
    fig,ax=plt.subplots(figsize=(9,5)); data=[group(x,g).score.to_numpy() for g in GROUPS]; ax.boxplot([a if len(a) else [np.nan] for a in data],tick_labels=GROUPS,showfliers=False); ax.set(ylabel='Absolute Evo2 score',title=f'Evo2 {variant}: scores by evolutionary group'); save(fig,out/'02_score_by_group.png')
    t=x.dropna(subset=['effect']); fig,ax=plt.subplots(figsize=(8,6)); ax.scatter(t.effect,t.score,s=6,alpha=.25,color='#6366F1'); ax.set(xlabel='Absolute MPRA effect',ylabel='Absolute Evo2 score',title=f'Evo2 {variant}: experimental vs predicted magnitude'); save(fig,out/'03_mpra_vs_score.png')
    fig,ax=plt.subplots(figsize=(9,5)); counts=[len(group(x,g)) for g in GROUPS]; ax.bar(GROUPS,counts,color=[COLORS[g] for g in GROUPS]); ax.set(ylabel='Scored MPRA observations',title=f'Evo2 {variant}: evolutionary group coverage'); save(fig,out/'04_group_coverage.png')

def metrics(df,out,variant):
    summary=stats(df,'Evo2',variant); out.mkdir(parents=True,exist_ok=True); summary.to_csv(out/'group_summary.csv',index=False)
    fig,ax=plt.subplots(figsize=(11,6))
    for g in GROUPS: roc(ax,group(df,g),g,COLORS[g])
    format_roc(ax); ax.legend(loc='center left',bbox_to_anchor=(1.01,.5),fontsize=9); ax.set_title(f'Evo2 {variant}: ROC by evolutionary group'); save(fig,out/'01_roc_by_group.png')
    for metric,title,filename in [('Kendall_tau',"Kendall's tau vs |MPRA Value|",'02_kendall_tau.png'),('Mean_abs_score','Mean absolute Evo2 score','03_mean_score.png')]:
        fig,ax=plt.subplots(figsize=(10,5)); vals=summary[metric].to_numpy(float); bars=ax.bar(GROUPS,np.nan_to_num(vals,nan=0),color=[COLORS[g] for g in GROUPS]); ax.set(ylabel=title,title=f'Evo2 {variant}: {title}'); ax.axhline(0,color='gray',lw=1)
        for b,v in zip(bars,vals): ax.annotate(f'{v:.3f}' if np.isfinite(v) else 'N/A',(b.get_x()+b.get_width()/2, v if np.isfinite(v) else 0),xytext=(0,6 if not np.isfinite(v) or v>=0 else -16),textcoords='offset points',ha='center',fontsize=9)
        save(fig,out/filename)
    if 'te_status' in df:
        te=df.te_status.astype(str).str.strip().str.upper().eq('TE')
        fig,axes=plt.subplots(1,2,figsize=(16,6),sharex=True,sharey=True)
        for ax,flag,label in zip(axes,[True,False],['TE','Non-TE']):
            subset=df[te.eq(flag)]
            for g in GROUPS: roc(ax,group(subset,g),g,COLORS[g])
            format_roc(ax); ax.set_title(f'{label} (n={len(subset)})'); ax.legend(fontsize=8)
        fig.suptitle(f'Evo2 {variant}: TE vs Non-TE'); save(fig,out/'04_te_vs_non_te.png')
    if 'Element' in df:
        fig,axes=plt.subplots(1,3,figsize=(21,5))
        for ax,gene in zip(axes,['BCL11A','IRF4','SORT1']):
            subset=df[df.Element.astype(str).str.contains(gene,case=False,regex=False,na=False)]
            for g in GROUPS: roc(ax,group(subset,g),g,COLORS[g])
            format_roc(ax); ax.set_title(f'{gene} (n={len(subset)})'); ax.legend(fontsize=7)
        fig.suptitle(f'Evo2 {variant}: gene element ROC'); save(fig,out/'05_gene_elements.png')
    return summary

def combined(snv,deletion,out):
    out.mkdir(parents=True,exist_ok=True)
    s=pd.concat([stats(snv,'Evo2','SNV'),stats(deletion,'Evo2','Deletion')],ignore_index=True)
    s.to_csv(out/'evo2_snv_deletion_summary.csv',index=False)
    # Do not compare raw scores across distinct scoring windows.
    for metric,name in [('AUC','ROC AUC'),('Kendall_tau',"Kendall's tau")]:
        fig,ax=plt.subplots(figsize=(11,5)); xx=np.arange(len(GROUPS)); w=.38
        for offset,v,c in [(-w/2,'SNV','#6366F1'),(w/2,'Deletion','#F0523A')]:
            vals=s[s.Variant.eq(v)].set_index('Group').reindex(GROUPS)[metric].to_numpy(float)
            bars=ax.bar(xx+offset,np.nan_to_num(vals,nan=0),width=w,label=v,color=c)
            for b,val in zip(bars,vals):
                if not np.isfinite(val): ax.annotate('N/A',(b.get_x()+b.get_width()/2,0),xytext=(0,5),textcoords='offset points',ha='center',fontsize=8)
        ax.set_xticks(xx,GROUPS); ax.set(ylabel=name,title=f'Evo2 SNVs vs deletions: {name}'); ax.legend(); save(fig,out/f'{metric.lower()}_comparison.png')
    fig,axes=plt.subplots(1,2,figsize=(16,6))
    for ax,df,label in zip(axes,[snv,deletion],['SNV','Deletion']):
        for g in GROUPS: roc(ax,group(df,g),g,COLORS[g])
        format_roc(ax); ax.set_title(label); ax.legend(fontsize=8)
    fig.suptitle('Evo2: SNV and deletion ROC (separate panels)'); save(fig,out/'roc_side_by_side.png')
    fig,ax=plt.subplots(figsize=(10,6))
    for df,ls,label in [(snv,'-','SNV'),(deletion,'--','Deletion')]:
        for g in GROUPS: roc(ax,group(df,g),f'{label} / {g}',COLORS[g],ls)
    format_roc(ax); ax.legend(loc='center left',bbox_to_anchor=(1.01,.5),fontsize=7); ax.set_title('Evo2 SNV + deletion ROC overlay'); save(fig,out/'roc_overlay.png')

def all_models(master,snv,deletion,out,model_map):
    """Other models are scored ONLY if their actual columns are present in the master file.
    Configure via --models 'CADD:CADD_raw_score,AVI:AVI_SCORE,...'.
    """
    out.mkdir(parents=True,exist_ok=True)
    frames=[snv.assign(Model='Evo2'),deletion.assign(Model='Evo2')]
    if model_map:
        for pair in model_map.split(','):
            name,col=pair.split(':',1)
            if col not in master: print(f'SKIP {name}: {col} not in master'); continue
            for variant in ['SNV','Deletion']:
                x=master[master.variant_type.eq(variant)].copy()
                x['score']=pd.to_numeric(x[col],errors='coerce')
                # These columns are not guaranteed to be oriented toward significance.
                # Signed model columns must be explicitly transformed by the researcher.
                frames.append(x.assign(Model=name))
    all_df=pd.concat(frames,ignore_index=True)
    summary=pd.concat([stats(g,name,variant) for (name,variant),g in all_df.groupby(['Model','variant_type'],dropna=False)],ignore_index=True)
    summary.to_csv(out/'all_models_metrics.csv',index=False)
    for metric in ['AUC','Kendall_tau']:
        for variant in ['SNV','Deletion']:
            subset=summary[summary.Variant.eq(variant)]
            fig,ax=plt.subplots(figsize=(12,5)); models=list(subset.Model.unique()); xx=np.arange(len(GROUPS)); width=.8/max(1,len(models))
            for i,name in enumerate(models):
                vals=subset[subset.Model.eq(name)].set_index('Group').reindex(GROUPS)[metric].to_numpy(float)
                ax.bar(xx-.4+width*(i+.5),np.nan_to_num(vals,nan=0),width=width,label=name)
            ax.set_xticks(xx,GROUPS); ax.set(ylabel=metric,title=f'{variant}: model comparison ({metric}; N/A bars are zero height)'); ax.legend(); save(fig,out/f'{variant.lower()}_{metric.lower()}_models.png')
    fig,axes=plt.subplots(1,2,figsize=(16,6))
    for ax,variant in zip(axes,['SNV','Deletion']):
        for name,g in all_df[all_df.variant_type.eq(variant)].groupby('Model'):
            roc(ax,group(g,'Baseline'),name,None)
        format_roc(ax); ax.set_title(variant); ax.legend(fontsize=8)
    fig.suptitle('All available models: overall ROC, SNV vs deletion'); save(fig,out/'all_models_roc_side_by_side.png')
    print('IMPORTANT: Other model scores are used as-is. Verify score direction and transformations before interpreting their AUCs.')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=ROOT)
    p.add_argument('--mode',choices=['deletion','evo2-combined','all-models','all'],default='all')
    p.add_argument('--deletion-file',default=None)
    p.add_argument('--models',default='',help='Actual column mappings, e.g. CADD:CADD_raw_score,AVI:AVI_SCORE')
    args=p.parse_args(); root=args.root
    master=prepare_master(root)
    ss,sk=snv_scores(root); snv=merge_scores(master,ss,sk,'SNV')
    ds,dk=deletion_scores(root,args.deletion_file); deletion=merge_scores(master,ds,dk,'Deletion')
    if deletion.score.notna().sum()==0:
        raise ValueError('Zero deletion scores matched MPRA. Check Variant_ID format and deletion representation before plotting.')
    base=root/'evo2_results/plots'
    if args.mode in ('deletion','all'):
        exploratory(deletion,base/'deletions/exploratory','Deletion')
        metrics(deletion,base/'deletions/metrics','Deletion')
    if args.mode in ('evo2-combined','all'): combined(snv,deletion,base/'combined_evo2')
    if args.mode in ('all-models','all'): all_models(master,snv,deletion,base/'all_models',args.models)
    print('Finished; outputs under',base)
