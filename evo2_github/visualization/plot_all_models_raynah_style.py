#!/usr/bin/env python3
"""Five Raynah-style figures for SNV, deletion, and combined panels.

All models are compared on a common, complete-case subset within each cohort.
Specify validated score directions with --models; e.g. name:column:abs or name:column:raw.
ROC uses MPRA P-Value < 1e-5. Kendall uses |MPRA Value|.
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
PALETTE=dict(zip(GROUPS,COLORS))
GENES=['BCL11A','IRF4','SORT1']
plt.rcParams.update({'figure.facecolor':'white','axes.facecolor':'#E5ECF6','axes.grid':True,'grid.color':'white','axes.spines.top':False,'axes.spines.right':False,'font.size':10})

def load(path):
    df=pd.read_csv(path,sep='\t',dtype={'Chromosome':'string'},low_memory=False)
    needed=['variant_type','conservation_level','P-Value','Value','Element','Evo2_SNV_Abs','Evo2_Deletion_8bp_Abs']
    missing=[c for c in needed if c not in df]
    if missing: raise ValueError('Missing columns: '+str(missing))
    df['variant_type']=df['variant_type'].astype('string').str.lower().str.strip()
    df['clade_normalized']=df['conservation_level'].astype('string').fillna('').str.strip().str.lower().str.replace(r'[_-]+',' ',regex=True).str.replace(r'\s+',' ',regex=True)
    df['p']=pd.to_numeric(df['P-Value'],errors='coerce')
    df['effect_abs']=pd.to_numeric(df['Value'],errors='coerce').abs()
    df['significant']=df['p']<1e-5
    return df

def parse_models(spec,df):
    models=[]
    for item in spec.split(','):
        parts=item.strip().split(':')
        if len(parts)!=3 or parts[2] not in ('raw','abs','neg','negabs'):
            raise ValueError('Model syntax must be Name:column:raw|abs|neg|negabs; got '+item)
        name,col,mode=parts
        if col not in df: raise ValueError(f'Missing model column {col}')
        models.append((name,col,mode))
    if len(set(n for n,_,_ in models))!=len(models): raise ValueError('Duplicate model names')
    return models

def prepare(df,variant,models,matched=True):
    x=df[df.variant_type.eq(variant)].copy()
    for name,col,mode in models:
        vals=pd.to_numeric(x[col],errors='coerce')
        x[name]=vals.abs() if mode=='abs' else (-vals.abs() if mode=='negabs' else -vals if mode=='neg' else vals)
    x['Evo2']=pd.to_numeric(x['Evo2_SNV_Abs' if variant=='snv' else 'Evo2_Deletion_8bp_Abs'],errors='coerce')
    names=[n for n,_,_ in models]+['Evo2']
    if matched: x=x.dropna(subset=names+['p','effect_abs'])
    print(f'{variant}: {len(x):,} matched MPRA observations; {x[["Chromosome","Position","Ref","Alt"]].drop_duplicates().shape[0]:,} unique variants')
    return x,names

def subset(x,g): return x if g=='Baseline' else x[x.clade_normalized.eq(g.lower())]

def roc(ax,x,score,label,color,ls='-'):
    z=x.dropna(subset=[score,'p']); y=z.significant.astype(int)
    if len(z)<3 or y.nunique()!=2 or z[score].nunique()<2:
        print(f'ROC N/A {label}: n={len(z)}, classes={y.nunique()}'); return np.nan,len(z)
    auc=roc_auc_score(y,z[score]); fpr,tpr,_=roc_curve(y,z[score]); ax.plot(fpr,tpr,color=color,ls=ls,lw=1.65,label=f'{label} (AUC {auc:.3f})')
    return float(auc),len(z)

def fmt(ax):
    ax.plot([0,1],[0,1],':',color='#777777',lw=1.3,label='Chance'); ax.set(xlim=(0,1),ylim=(0,1.02),xlabel='False positive rate',ylabel='True positive rate')

def save(fig,out,name):
    out.mkdir(parents=True,exist_ok=True); path=out/name; fig.savefig(path,dpi=210,bbox_inches='tight'); plt.close(fig); print('Saved:',path)

def measures(x,names,variant):
    rows=[]
    for name in names:
        for g in GROUPS:
            z=subset(x,g).dropna(subset=[name,'p','effect_abs'])
            auc=roc_auc_score(z.significant,z[name]) if len(z)>2 and z.significant.nunique()==2 and z[name].nunique()>1 else np.nan
            tau=kendalltau(z[name],z.effect_abs).statistic if len(z)>2 and z[name].nunique()>1 and z.effect_abs.nunique()>1 else np.nan
            rows.append(dict(variant_type=variant,model=name,group=g,n=len(z),significant=int(z.significant.sum()),non_significant=int((~z.significant).sum()),auc=auc,kendall_tau=tau,mean_score=z[name].mean()))
    return pd.DataFrame(rows)

def roc_figure(x,names,out,title):
    fig,ax=plt.subplots(figsize=(12,7))
    styles=['-','--',':','-.']
    for i,g in enumerate(GROUPS):
        for j,name in enumerate(names): roc(ax,subset(x,g),name,f'{g} · {name}',PALETTE[g],styles[j%4])
    fmt(ax); ax.set_title(title); ax.legend(loc='center left',bbox_to_anchor=(1.01,.5),fontsize=7,ncol=1); save(fig,out,'01_roc_curves.png')

def grouped_bars(summary,names,out,metric,title,filename):
    fig,ax=plt.subplots(figsize=(max(10,len(names)*2.4),6)); xx=np.arange(len(names)); w=.8/len(GROUPS)
    for i,g in enumerate(GROUPS):
        vals=[summary.loc[(summary.model==name)&(summary.group==g),metric].iloc[0] for name in names]
        bars=ax.bar(xx-.4+(i+.5)*w,np.nan_to_num(vals,nan=0),width=w,label=g,color=PALETTE[g])
        for b,v in zip(bars,vals):
            ax.annotate(f'{v:.3f}' if np.isfinite(v) else 'N/A',(b.get_x()+b.get_width()/2,v if np.isfinite(v) else 0),xytext=(0,3 if not np.isfinite(v) or v>=0 else -14),textcoords='offset points',ha='center',fontsize=7,rotation=90)
    ax.axhline(0,color='#555',lw=.8); ax.set_xticks(xx,names); ax.set(ylabel=title,title=title); ax.legend(title='Evolutionary group',bbox_to_anchor=(1.01,1),loc='upper left'); save(fig,out,filename)

def mean_panels(summary,names,out,title):
    fig,axes=plt.subplots(1,len(names),figsize=(max(12,4.0*len(names)),5.5),squeeze=False)
    for ax,name in zip(axes[0],names):
        vals=[summary.loc[(summary.model==name)&(summary.group==g),'mean_score'].iloc[0] for g in GROUPS]
        bars=ax.bar(np.arange(5),np.nan_to_num(vals,nan=0),color=COLORS)
        ax.set_xticks(range(5),GROUPS,rotation=35,ha='right'); ax.set_title(name); ax.set_ylabel('Mean transformed score')
        for b,v in zip(bars,vals): ax.annotate(f'{v:.3f}' if np.isfinite(v) else 'N/A',(b.get_x()+b.get_width()/2,v if np.isfinite(v) else 0),xytext=(0,3),textcoords='offset points',ha='center',fontsize=8)
    fig.suptitle(title); fig.tight_layout(); save(fig,out,'03_mean_model_score.png')

def te_panels(x,names,out,title):
    if 'te_status' not in x: return
    te=x.te_status.astype('string').fillna('').str.strip().str.lower().eq('te')
    fig,axes=plt.subplots(1,2,figsize=(17,6),sharex=True,sharey=True)
    styles=['-','--',':','-.']
    for ax,flag,label in zip(axes,[True,False],['TE','Non-TE']):
        z=x[te.eq(flag)]
        for g in GROUPS:
            for j,name in enumerate(names): roc(ax,subset(z,g),name,f'{g} · {name}',PALETTE[g],styles[j%4])
        fmt(ax); ax.set_title(f'{label} (n={len(z):,})')
    handles,labels=axes[0].get_legend_handles_labels(); fig.legend(handles,labels,loc='center left',bbox_to_anchor=(.81,.5),fontsize=7)
    fig.subplots_adjust(right=.79,wspace=.25,top=.86); fig.suptitle(title); save(fig,out,'04_te_vs_non_te.png')

def gene_panels(x,names,out,title):
    fig,axes=plt.subplots(1,3,figsize=(21,6)); styles=['-','--',':','-.']
    for ax,gene in zip(axes,GENES):
        z=x[x.Element.astype('string').str.contains(gene,case=False,regex=False,na=False)]
        for g in GROUPS:
            for j,name in enumerate(names): roc(ax,subset(z,g),name,f'{g} · {name}',PALETTE[g],styles[j%4])
        fmt(ax); ax.set_title(f'{gene} (n={len(z):,})')
        ax.legend(fontsize=6,loc='upper left')
    fig.suptitle(title); fig.tight_layout(); save(fig,out,'05_gene_elements.png')

def make_five(x,names,out,title,variant):
    summary=measures(x,names,variant); out.mkdir(parents=True,exist_ok=True); summary.to_csv(out/'metrics_summary.csv',index=False)
    roc_figure(x,names,out,title+' · ROC curves')
    grouped_bars(summary,names,out,'kendall_tau',title+' · Kendall tau vs |MPRA effect|','02_kendall_tau.png')
    mean_panels(summary,names,out,title+' · mean model score (different scales)')
    te_panels(x,names,out,title+' · TE vs Non-TE ROC')
    gene_panels(x,names,out,title+' · gene-element ROC')
    return summary

def combined_panels(snv,deletion,names,out):
    out.mkdir(parents=True,exist_ok=True)
    summaries=[]
    for variant,x in [('SNV',snv),('Deletion',deletion)]: summaries.append(measures(x,names,variant))
    s=pd.concat(summaries,ignore_index=True); s.to_csv(out/'metrics_summary.csv',index=False)
    # Five corresponding figures with separate variant panels, preserving score scales.
    fig,axes=plt.subplots(1,2,figsize=(18,7))
    for ax,(label,x) in zip(axes,[('SNV',snv),('Deletion',deletion)]):
        for g in GROUPS:
            for j,name in enumerate(names): roc(ax,subset(x,g),name,f'{g} · {name}',PALETTE[g],['-','--',':','-.'][j%4])
        fmt(ax); ax.set_title(label); ax.legend(fontsize=6)
    fig.suptitle('SNVs and deletions · ROC curves (separate panels)'); save(fig,out,'01_roc_curves.png')
    for metric,filename,title in [('kendall_tau','02_kendall_tau.png',"Kendall's tau"),('mean_score','03_mean_model_score.png','Mean model score (within-model scales only)')]:
        fig,axes=plt.subplots(1,2,figsize=(17,6))
        for ax,variant in zip(axes,['SNV','Deletion']):
            z=s[s.variant_type.eq(variant)]; xx=np.arange(len(names)); w=.8/5
            for i,g in enumerate(GROUPS):
                vals=[z.loc[(z.model==name)&(z.group==g),metric].iloc[0] for name in names]
                ax.bar(xx-.4+(i+.5)*w,np.nan_to_num(vals,nan=0),width=w,label=g,color=PALETTE[g])
            ax.set_xticks(xx,names,rotation=20); ax.set_title(variant); ax.axhline(0,color='#555',lw=.8)
        axes[-1].legend(bbox_to_anchor=(1.01,1)); fig.suptitle(title); save(fig,out,filename)
    for fname,filter_fn,title in [('04_te_vs_non_te.png',lambda x,tag:x[x.te_status.astype('string').fillna('').str.lower().str.strip().eq(tag)],'TE vs Non-TE'),('05_gene_elements.png',lambda x,tag:x[x.Element.astype('string').str.contains(tag,case=False,regex=False,na=False)],'Gene elements')]:
        tags=['te','non-te'] if fname.startswith('04') else GENES
        fig,axes=plt.subplots(2,len(tags),figsize=(7*len(tags),11),squeeze=False)
        for i,(variant,x) in enumerate([('SNV',snv),('Deletion',deletion)]):
            for j,tag in enumerate(tags):
                if fname.startswith('04'):
                    z=filter_fn(x,'te'); z=z if tag=='te' else x.drop(z.index)
                else: z=filter_fn(x,tag)
                ax=axes[i,j]
                for g in GROUPS:
                    for k,name in enumerate(names): roc(ax,subset(z,g),name,f'{g} · {name}',PALETTE[g],['-','--',':','-.'][k%4])
                fmt(ax); ax.set_title(f'{variant} · {tag} (n={len(z):,})'); ax.legend(fontsize=6)
        fig.suptitle(title+' · separate SNV and deletion panels'); fig.tight_layout(); save(fig,out,fname)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path('/data/upadhyayullava/evo2'))
    p.add_argument('--models',default='CADD:CADD_raw_score:abs,raw_score (unverified):raw_score:abs,AVI_SCORE (unverified):AVI_SCORE:abs',help='Comma-separated Name:column:raw|abs|neg|negabs. Verify model identity and direction before interpreting.')
    p.add_argument('--unmatched',action='store_true',help='Allow model-specific missingness (not recommended for head-to-head comparison)')
    args=p.parse_args(); root=args.root
    df=load(root/'evo2_results/combined_model_scores.tsv'); models=parse_models(args.models,df)
    print('MODEL MAPPING:',models,'\nCAUTION: verify model identities and transformations before interpreting results.')
    snv,names=prepare(df,'snv',models,not args.unmatched)
    deletion,_=prepare(df,'deletion',models,not args.unmatched)
    if not len(snv) or not len(deletion): raise ValueError('No matched observations. Check variant_type labels and columns.')
    base=root/'evo2_results/plots/all_models/raynah_style'
    make_five(snv,names,base/'snv','All models · SNV','SNV')
    make_five(deletion,names,base/'deletions','All models · deletions','Deletion')
    combined_panels(snv,deletion,names,base/'combined')
    print('Finished:',base)
