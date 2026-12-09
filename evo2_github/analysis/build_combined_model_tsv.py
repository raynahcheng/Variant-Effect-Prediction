#!/usr/bin/env python3
"""Join observed MPRA rows to Evo2 SNV/deletion scores and available model columns.
No imputation, no invented predictors, no forced matching by row order.
"""
import argparse
from pathlib import Path
import pandas as pd
from plot_pipeline import prepare_master, read, normalize, KEY, find_deletion_file

DEFAULT_ROOT=Path('/data/upadhyayullava/evo2')

def merge_one(master, file, score_name, candidate_cols, kind):
    data=read(file)
    scorecol=next((c for c in candidate_cols if c in data.columns),None)
    if scorecol is None:
        raise ValueError(f'{kind}: none of {candidate_cols} found in {file}; actual columns: {list(data.columns)}')
    if all(c in data.columns for c in KEY):
        data=normalize(data); keys=KEY
    elif 'Variant_ID' in data.columns and 'Variant_ID' in master.columns:
        keys=['Variant_ID']
        data['Variant_ID']=data['Variant_ID'].astype('string').str.strip()
        master['Variant_ID']=master['Variant_ID'].astype('string').str.strip()
    else:
        raise ValueError(f'{kind}: no compatible variant keys. Check master and {file} columns; refusing to align by row position.')
    data[score_name]=pd.to_numeric(data[scorecol],errors='coerce')
    data=data[keys+[score_name]].dropna(subset=keys)
    conflicting=data.groupby(keys,dropna=False)[score_name].nunique(dropna=True)
    if (conflicting>1).any():
        raise ValueError(f'{kind}: {(conflicting>1).sum()} variant keys have conflicting scores')
    data=data.drop_duplicates(keys)
    mask=master['variant_type'].eq(kind)
    subset=master.loc[mask].copy().merge(data,on=keys,how='left',validate='many_to_one')
    print(f'{kind}: {len(subset):,} MPRA observations; {subset[score_name].notna().sum():,} with {score_name}; {len(data):,} scored variant IDs')
    return subset

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--root',type=Path,default=DEFAULT_ROOT)
    ap.add_argument('--deletion-file',type=Path)
    ap.add_argument('--extra-models',default='',help='Comma-separated model_name:column_name mappings from master TSV')
    args=ap.parse_args()
    root=args.root
    master=prepare_master(root)
    master.insert(0,'MPRA_Row_ID',range(1,len(master)+1))
    snv=merge_one(master,root/'evo2_results/all_scores/evo2_complete_scores.csv','Evo2_SNV_Signed',['Evo2_Mean'],'SNV')
    deletion_file=args.deletion_file or find_deletion_file(root,None)
    if deletion_file is None: raise FileNotFoundError('No deletion checkpoint found')
    dele=merge_one(master,deletion_file,'Evo2_Deletion_8bp_Signed',['Evo2_Deletion_8bp_Mean','Evo2_Mean'],'Deletion')
    combined=pd.concat([snv,dele],ignore_index=True,sort=False).sort_values('MPRA_Row_ID')
    # Retain every original master column, including other predictors already in the master.
    for c in ('Evo2_SNV_Signed','Evo2_Deletion_8bp_Signed'):
        combined[c.replace('_Signed','_Abs')]=combined[c].abs()
    combined['MPRA_Abs_Value']=pd.to_numeric(combined['Value'],errors='coerce').abs()
    combined['MPRA_Significant_p_lt_1e-5']=pd.to_numeric(combined['P-Value'],errors='coerce').lt(1e-5).where(combined['P-Value'].notna(),pd.NA)
    extras=[]
    for entry in filter(None,(x.strip() for x in args.extra_models.split(','))):
        if ':' not in entry: raise ValueError(f'Expected Model:Column mapping, got {entry}')
        name,col=entry.split(':',1)
        if col not in combined.columns: raise ValueError(f'Missing column for {name}: {col}')
        extras.append((name,col))
    out=root/'evo2_results/combined_model_scores.tsv'
    out.parent.mkdir(parents=True,exist_ok=True)
    combined.to_csv(out,sep='\t',index=False)
    print('\nSaved:',out)
    print('Rows:',len(combined),'SNVs:',len(snv),'Deletions:',len(dele))
    print('Columns:',list(combined.columns))
    print('Evo2 SNV scored:',combined.Evo2_SNV_Signed.notna().sum())
    print('Evo2 deletion scored:',combined.Evo2_Deletion_8bp_Signed.notna().sum())
    print('Requested other models:',extras or 'none (all existing master columns retained)')
    if combined.Evo2_Deletion_8bp_Signed.notna().sum()==0:
        print('WARNING: ZERO matched deletions. Do not interpret the combined TSV until matching is resolved.')
    print('Note: Signed SNV and 8bp deletion scores are not directly comparable on raw scale.')

if __name__=='__main__': main()
