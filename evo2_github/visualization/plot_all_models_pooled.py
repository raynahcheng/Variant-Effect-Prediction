#!/usr/bin/env python3
"""Five Raynah-style figures pooling SNVs and deletions without separate panels.

To avoid mixing incomparable raw SNV/deletion scales, every predictor is
converted to a within-variant-type percentile (0-1) before pooling.
Model identities/directions must be validated before scientific interpretation.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import kendalltau
from sklearn.metrics import roc_auc_score, roc_curve

GROUPS=['Baseline','Mammals','Primates','Apes','Great Apes']
COLORS=['#454545','#6366F1','#F0523A','#00C99A','#A855F7']
GENES=['BCL11A','IRF4','SORT1']
plt.rcParams.update({'figure.facecolor':'white','axes.facecolor':'#E5ECF6','axes.grid':True,'grid.color':'white','axes.spines.top':False,'axes.spines.right':False,'font.size':10})

def parse_models(spec,df):
    models=[]
    for item in spec.split(','):
        parts=item.strip().split(':')
        if len(parts)!=3 or parts[2] not in ('raw','abs','neg','negabs'):
            raise ValueError('Use ModelName:column:raw|abs|neg|negabs, separated by commas')
        name,col,mode=parts
        if col not in df: raise ValueError('Missing column: '+col)
        models.append((name,col,mode))
    if len({x[0] for x in models})!=len(models): raise ValueError('Model names must be unique')
    if any(x[0]=='Evo2' for x in models): raise ValueError('Evo2 is included automatically')
    return models

def prepare(path,spec):
    df=pd.read_csv(path,sep='\t',dtype={'Chromosome':'string'},low_memory=False)
    models=parse_models(spec,df)
    df['variant_type']=df['variant_type'].astype('string').str.lower().str.strip()
    df=df[df['variant_type'].isin(['snv','deletion'])].copy()
    df['group']=df['conservation_level'].astype('string').fillna('').str.strip().str.lower().str.replace(r'[_-]+',' ',regex=True).str.replace(r'\s+',' ',regex=True)
    df['p']=pd.to_numeric(df['P-Value'],errors='coerce')
    df['effect_abs']=pd.to_numeric(df['Value'],errors='coerce').abs()
    df['label']=df['p']<1e-5
    names=[name for name,_,_ in models]+['Evo2']
    for name,col,mode in models:
        x=pd.to_numeric(df[col],errors='coerce')
        df[name]=x.abs() if mode=='abs' else -x.abs() if mode=='negabs' else -x if mode=='neg' else x
    df['Evo2']=np.where(df.variant_type.eq('snv'),pd.to_numeric(df['Evo2_SNV_Abs'],errors='coerce'),pd.to_numeric(df['Evo2_Deletion_8bp_Abs'],errors='coerce'))
    # Matched cohort: all models must have valid scores and MPRA measurements.
    df=df.dropna(subset=names+['p','effect_abs']).copy()
    # Normalize within each variant type. A percentile of 0.9 means top 10%
    # for that predictor within its own SNV or deletion cohort.
    for name in names:
        df[name]=df.groupby('variant_type')[name].rank(method='average',pct=True)
    print('Matched observations by variant type:\n'+df.variant_type.value_counts().to_string())
    print('Model mappings:',models,'; Evo2 = absolute score, per type')
    print('CAUTION: model labels and transformations require confirmation.')
    return df,names

def sub(df,g): return df if g=='Baseline' else df[df.group.eq(g.lower())]

def auc_of(z,name):
    if len(z)<3 or z.label.nunique()!=2 or z[name].nunique()<2: return np.nan
    return float(roc_auc_score(z.label.astype(int),z[name]))

def draw_roc(ax,z,name,group,style):
    a=auc_of(z,name)
    if not np.isfinite(a): return
    fpr,tpr,_=roc_curve(z.label.astype(int),z[name]); ax.plot(fpr,tpr,color=COLORS[GROUPS.index(group)],ls=style,lw=1.6,label=f'{group} · {name} (AUC {a:.3f})')

def axes_style(ax):
    ax.plot([0,1],[0,1],':',color='gray',lw=1.2,label='Chance')
    ax.set(xlim=(0,1),ylim=(0,1.02),xlabel='False positive rate',ylabel='True positive rate')

def save(fig,out,name):
    out.mkdir(parents=True,exist_ok=True)
    fig.savefig(out/name,dpi=210,bbox_inches='tight'); plt.close(fig)
    print('Saved:',out/name)

def summarize(df,names,out):
    rows=[]
    for name in names:
        for group in GROUPS:
            z=sub(df,group)
            tau=kendalltau(z[name],z.effect_abs).statistic if len(z)>2 and z[name].nunique()>1 and z.effect_abs.nunique()>1 else np.nan
            rows.append(dict(model=name,group=group,n=len(z),snv_n=int(z.variant_type.eq('snv').sum()),deletion_n=int(z.variant_type.eq('deletion').sum()),significant=int(z.label.sum()),non_significant=int((~z.label).sum()),auc=auc_of(z,name),kendall_tau=tau,mean_percentile=z[name].mean() if len(z) else np.nan))
    s=pd.DataFrame(rows); s.to_csv(out/'pooled_metrics_summary.csv',index=False)
    return s

def plot_roc(df,names,out):
    fig,ax=plt.subplots(figsize=(13,7)); styles=['-','--',':','-.']
    for g in GROUPS:
        for j,name in enumerate(names): draw_roc(ax,sub(df,g),name,g,styles[j%len(styles)])
    axes_style(ax); ax.set_title(f'ROC curves · pooled SNVs + deletions (n={len(df):,})')
    ax.legend(loc='center left',bbox_to_anchor=(1.01,.5),fontsize=7)
    save(fig,out,'01_roc_curves.png')

def plot_tau(s,names,out):
    fig,ax=plt.subplots(figsize=(max(11,2.7*len(names)),6)); xx=np.arange(len(names)); width=.8/5
    for i,g in enumerate(GROUPS):
        values=[s.loc[(s.model==name)&(s.group==g),'kendall_tau'].iloc[0] for name in names]
        bars=ax.bar(xx-.4+(i+.5)*width,[v if np.isfinite(v) else 0 for v in values],width=width,color=COLORS[i],label=g)
        for bar,v in zip(bars,values):
            ax.annotate(f'{v:.3f}' if np.isfinite(v) else 'N/A',(bar.get_x()+bar.get_width()/2,v if np.isfinite(v) else 0),xytext=(0,3 if not np.isfinite(v) or v>=0 else -14),textcoords='offset points',ha='center',fontsize=7,rotation=90)
    ax.axhline(0,color='#555',lw=.8); ax.set_xticks(xx,names); ax.set_ylabel("Kendall's tau vs |MPRA Value|")
    ax.set_title("Kendall's Tau · pooled SNVs + deletions"); ax.legend(title='Evolutionary group',bbox_to_anchor=(1.01,1),loc='upper left')
    save(fig,out,'02_kendall_tau.png')

def plot_means(s,names,out):
    fig,axes=plt.subplots(1,len(names),figsize=(max(12,4*len(names)),5.5),squeeze=False)
    for ax,name in zip(axes[0],names):
        values=[s.loc[(s.model==name)&(s.group==g),'mean_percentile'].iloc[0] for g in GROUPS]
        bars=ax.bar(range(5),[v if np.isfinite(v) else 0 for v in values],color=COLORS)
        ax.set_xticks(range(5),GROUPS,rotation=35,ha='right'); ax.set_title(name); ax.set_ylim(0,1.04)
        ax.set_ylabel('Mean within-type score percentile')
        for bar,v in zip(bars,values): ax.annotate(f'{v:.3f}' if np.isfinite(v) else 'N/A',(bar.get_x()+bar.get_width()/2,v if np.isfinite(v) else 0),xytext=(0,3),textcoords='offset points',ha='center',fontsize=8)
    fig.suptitle('Mean normalized model score · pooled SNVs + deletions'); fig.tight_layout()
    save(fig,out,'03_mean_model_score.png')

def plot_te(df,names,out):
    if 'te_status' not in df: return
    status=df.te_status.astype('string').fillna('').str.strip().str.lower()
    te=status.eq('te')
    print('TE status values:',status.value_counts(dropna=False).head(12).to_dict())
    fig,axes=plt.subplots(1,2,figsize=(17,6),sharex=True,sharey=True)
    for ax,mask,label in zip(axes,[te,~te],['TE','Non-TE / other']):
        z=df[mask]
        for g in GROUPS:
            for j,name in enumerate(names): draw_roc(ax,sub(z,g),name,g,['-','--',':','-.'][j%4])
        axes_style(ax); ax.set_title(f'{label} (n={len(z):,})')
    handles,labels=axes[0].get_legend_handles_labels(); fig.legend(handles,labels,loc='center left',bbox_to_anchor=(.81,.5),fontsize=7)
    fig.subplots_adjust(right=.79,wspace=.25,top=.86); fig.suptitle('TE vs Non-TE · pooled SNVs + deletions')
    save(fig,out,'04_te_vs_non_te.png')

def plot_genes(df,names,out):
    fig,axes=plt.subplots(1,3,figsize=(21,6))
    for ax,gene in zip(axes,GENES):
        z=df[df.Element.astype('string').str.contains(gene,case=False,regex=False,na=False)]
        for g in GROUPS:
            for j,name in enumerate(names): draw_roc(ax,sub(z,g),name,g,['-','--',':','-.'][j%4])
        axes_style(ax); ax.set_title(f'{gene} (n={len(z):,})'); ax.legend(fontsize=6,loc='upper left')
    fig.suptitle('Gene elements · pooled SNVs + deletions'); fig.tight_layout()
    save(fig,out,'05_gene_elements.png')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path('/data/upadhyayullava/evo2'))
    p.add_argument('--models',default='CADD:CADD_raw_score:abs,raw_score (unverified):raw_score:abs,AVI_SCORE (unverified):AVI_SCORE:abs',help='Comma-separated name:column:raw|abs|neg|negabs; verify model identity and direction')
    args=p.parse_args()
    df,names=prepare(args.root/'evo2_results/combined_model_scores.tsv',args.models)
    out=args.root/'evo2_results/plots/all_models/raynah_style/pooled'
    out.mkdir(parents=True,exist_ok=True)
    s=summarize(df,names,out)
    plot_roc(df,names,out); plot_tau(s,names,out); plot_means(s,names,out); plot_te(df,names,out); plot_genes(df,names,out)
    print('Done:',out)
