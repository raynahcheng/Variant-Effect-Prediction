#!/usr/bin/env python3
"""Resumable Evo2-40B NVIDIA API SNV scoring. Uses 1-based GRCh38 positions."""
import argparse, csv, json, os, random, signal, sys, time
from datetime import datetime, timezone
from pathlib import Path
import requests
from pyfaidx import Fasta

URL = 'https://health.api.nvidia.com/v1/biology/arc/evo2-40b/generate'
TOKENS = {'A':65,'C':67,'G':71,'T':84}
COMPLEMENT = str.maketrans('ACGT','TGCA')
FIELDS = ['Variant_ID','Chromosome','Position','Ref','Alt','Element','MPRA_Value','P_Value','GRCh38_REF','Evo2_Forward_REF_Logit','Evo2_Forward_ALT_Logit','Evo2_Forward','Evo2_Reverse_REF_Logit','Evo2_Reverse_ALT_Logit','Evo2_Reverse','Evo2_Mean','Timestamp']
STOP = False

def stop_handler(signum, frame):
    global STOP
    STOP = True
signal.signal(signal.SIGTERM, stop_handler)
signal.signal(signal.SIGINT, stop_handler)

def normalize_chrom(s):
    s = str(s).strip().removeprefix('chr').removeprefix('CHR')
    return s[:-2] if s.endswith('.0') else s

def score_logits(session, context, ref, alt, max_attempts=7):
    payload = {'sequence':context, 'num_tokens':1,'top_k':4,'enable_logits':True}
    for attempt in range(max_attempts):
        try:
            r = session.post(URL,json=payload,timeout=150)
            if r.status_code in (401,403):
                raise RuntimeError(f'API authentication/authorization error {r.status_code}: {r.text[:180]}')
            if r.status_code == 429 or 500 <= r.status_code <= 599:
                if attempt == max_attempts-1: r.raise_for_status()
                retry_after = r.headers.get('Retry-After','')
                try: delay = min(120, max(1,float(retry_after)))
                except ValueError: delay = min(120, 2**attempt + random.random())
                print(f'API HTTP {r.status_code}; waiting {delay:.1f}s',flush=True)
                time.sleep(delay)
                continue
            r.raise_for_status()
            data = r.json()
            logits = data['logits'][0]
            if len(logits) <= 84: raise ValueError('Missing 512-token logit vector')
            a,b = float(logits[TOKENS[ref]]),float(logits[TOKENS[alt]])
            if not all(map(__import__('math').isfinite,(a,b))): raise ValueError('Nonfinite API logits')
            return a,b,b-a
        except (requests.RequestException,KeyError,IndexError,TypeError,ValueError) as e:
            if attempt == max_attempts-1: raise
            delay = min(120,2**attempt+random.random())
            print(f'API request error ({type(e).__name__}); retrying in {delay:.1f}s',flush=True)
            time.sleep(delay)
    raise RuntimeError('Unreachable')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',required=True)
    p.add_argument('--fasta',required=True)
    p.add_argument('--output',required=True)
    p.add_argument('--errors',required=True)
    p.add_argument('--limit',type=int,default=0,help='Maximum new variants to attempt; 0 = all')
    p.add_argument('--pause',type=float,default=0.5)
    args=p.parse_args()
    key=os.environ.get('NVIDIA_API_KEY')
    if not key: sys.exit('Missing NVIDIA_API_KEY environment variable')
    genome=Fasta(args.fasta,as_raw=True,sequence_always_upper=True)
    out=Path(args.output); err=Path(args.errors)
    out.parent.mkdir(parents=True,exist_ok=True); err.parent.mkdir(parents=True,exist_ok=True)
    done=set()
    if out.exists() and out.stat().st_size:
        with out.open(newline='') as f:
            for row in csv.DictReader(f):
                if row.get('Variant_ID'): done.add(row['Variant_ID'])
    print(f'Resuming with {len(done)} completed variants',flush=True)
    session=requests.Session()
    session.headers.update({'Authorization':f'Bearer {key}','Content-Type':'application/json','Accept':'application/json'})
    attempted=0; success=0; failures=0; seen=set()
    with open(args.input,newline='') as f, out.open('a',newline='') as fout, err.open('a',newline='') as ferr:
        reader=csv.DictReader(f)
        if not reader.fieldnames: sys.exit('Empty input CSV')
        if not {'Chromosome','Position','Ref','Alt'}.issubset(reader.fieldnames):
            sys.exit('Input needs Chromosome,Position,Ref,Alt columns')
        writer=csv.DictWriter(fout,fieldnames=FIELDS)
        errors=csv.DictWriter(ferr,fieldnames=['Variant_ID','Error','Timestamp'])
        if fout.tell()==0: writer.writeheader(); fout.flush()
        if ferr.tell()==0: errors.writeheader(); ferr.flush()
        for row in reader:
            if STOP: break
            chrom=normalize_chrom(row['Chromosome']); ref=row['Ref'].strip().upper(); alt=row['Alt'].strip().upper()
            try: pos=int(float(row['Position']))
            except ValueError: continue
            vid=f'chr{chrom}:{pos}:{ref}>{alt}'
            if vid in done or vid in seen: continue
            seen.add(vid)
            if len(ref)!=1 or len(alt)!=1 or ref not in TOKENS or alt not in TOKENS or ref==alt: continue
            if args.limit and attempted>=args.limit: break
            attempted+=1
            print(f'[{attempted}] {vid}',flush=True)
            try:
                name=chrom if chrom in genome else 'chr'+chrom
                if name not in genome: raise ValueError(f'Chromosome {chrom} not in FASTA')
                # 0-based slicing: 2048 upstream bases; variant index 2048; 2047 downstream.
                if pos<=2048 or pos+2047>len(genome[name]): raise ValueError('Too close to chromosome boundary')
                seq=genome[name][pos-2049:pos+2047]
                if len(seq)!=4096: raise ValueError(f'Expected 4096 bases, got {len(seq)}')
                if seq[2048]!=ref: raise ValueError(f'GRCh38 REF mismatch: {seq[2048]} vs {ref}')
                if set(seq)-set('ACGT'): raise ValueError('Context contains ambiguous reference bases')
                fref,falt,fd=score_logits(session,seq[:2048],ref,alt)
                rc_context=seq[2049:].translate(COMPLEMENT)[::-1]
                rref,ralt,rd=score_logits(session,rc_context,ref.translate(COMPLEMENT),alt.translate(COMPLEMENT))
                result={'Variant_ID':vid,'Chromosome':chrom,'Position':pos,'Ref':ref,'Alt':alt,
                        'Element':row.get('Element',''),'MPRA_Value':row.get('MPRA_Value',row.get('Value','')),
                        'P_Value':row.get('P_Value',row.get('P-Value','')),'GRCh38_REF':seq[2048],
                        'Evo2_Forward_REF_Logit':fref,'Evo2_Forward_ALT_Logit':falt,'Evo2_Forward':fd,
                        'Evo2_Reverse_REF_Logit':rref,'Evo2_Reverse_ALT_Logit':ralt,'Evo2_Reverse':rd,
                        'Evo2_Mean':(fd+rd)/2,'Timestamp':datetime.now(timezone.utc).isoformat()}
                writer.writerow(result); fout.flush(); os.fsync(fout.fileno())
                success+=1
                print(f'  saved: forward={fd:.5f}, reverse={rd:.5f}, mean={(fd+rd)/2:.5f}',flush=True)
            except Exception as e:
                errors.writerow({'Variant_ID':vid,'Error':str(e),'Timestamp':datetime.now(timezone.utc).isoformat()})
                ferr.flush(); failures+=1
                print(f'  ERROR {type(e).__name__}: {e}',flush=True)
                if 'authentication/authorization' in str(e): break
            time.sleep(max(0,args.pause))
    print(f'Finished: {success} saved, {failures} errors, {len(done)} previously completed',flush=True)

if __name__=='__main__': main()
