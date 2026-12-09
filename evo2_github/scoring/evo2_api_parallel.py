#!/usr/bin/env python3
"""Concurrent, resumable Evo2-40B NVIDIA API SNV scoring (GRCh38, 1-based)."""
import argparse
import csv
import math
import os
import random
import signal
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from datetime import datetime, timezone
from pathlib import Path

import requests
from pyfaidx import Fasta

URL = 'https://health.api.nvidia.com/v1/biology/arc/evo2-40b/generate'
TOKENS = {'A': 65, 'C': 67, 'G': 71, 'T': 84}
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
FIELDS = ['Variant_ID','Chromosome','Position','Ref','Alt','Element','MPRA_Value','P_Value','GRCh38_REF','Evo2_Forward_REF_Logit','Evo2_Forward_ALT_Logit','Evo2_Forward','Evo2_Reverse_REF_Logit','Evo2_Reverse_ALT_Logit','Evo2_Reverse','Evo2_Mean','Timestamp']
STOP = threading.Event()
LOCAL = threading.local()


def stop_handler(signum, frame):
    STOP.set()

signal.signal(signal.SIGTERM, stop_handler)
signal.signal(signal.SIGINT, stop_handler)


def normalize_chrom(s):
    s = str(s).strip().removeprefix('chr').removeprefix('CHR')
    return s[:-2] if s.endswith('.0') else s


def get_session(key):
    if not hasattr(LOCAL, 'session'):
        s = requests.Session()
        s.headers.update({'Authorization': f'Bearer {key}', 'Content-Type': 'application/json', 'Accept': 'application/json'})
        LOCAL.session = s
    return LOCAL.session


def score_logits(session, context, ref, alt, max_attempts=7):
    payload = {'sequence': context, 'num_tokens': 1, 'top_k': 4, 'enable_logits': True}
    for attempt in range(max_attempts):
        try:
            r = session.post(URL, json=payload, timeout=150)
            if r.status_code in (401, 403):
                raise RuntimeError(f'API authentication/authorization error {r.status_code}: {r.text[:180]}')
            if r.status_code == 429 or 500 <= r.status_code <= 599:
                if attempt == max_attempts - 1:
                    r.raise_for_status()
                try:
                    delay = min(120, max(1, float(r.headers.get('Retry-After', ''))))
                except ValueError:
                    delay = min(120, 2 ** attempt + random.random())
                print(f'API HTTP {r.status_code}; retrying in {delay:.1f}s', flush=True)
                time.sleep(delay)
                continue
            r.raise_for_status()
            logits = r.json()['logits'][0]
            if len(logits) <= 84:
                raise ValueError('Missing 512-token logit vector')
            a, b = float(logits[TOKENS[ref]]), float(logits[TOKENS[alt]])
            if not math.isfinite(a) or not math.isfinite(b):
                raise ValueError('Nonfinite API logits')
            return a, b, b - a
        except (requests.RequestException, KeyError, IndexError, TypeError, ValueError) as e:
            if attempt == max_attempts - 1:
                raise
            delay = min(120, 2 ** attempt + random.random())
            print(f'API error ({type(e).__name__}); retrying in {delay:.1f}s', flush=True)
            time.sleep(delay)
    raise RuntimeError('Retries exhausted')


def prepare_variant(row, genome):
    chrom = normalize_chrom(row['Chromosome'])
    ref, alt = row['Ref'].strip().upper(), row['Alt'].strip().upper()
    pos = int(float(row['Position']))
    vid = f'chr{chrom}:{pos}:{ref}>{alt}'
    if len(ref) != 1 or len(alt) != 1 or ref not in TOKENS or alt not in TOKENS or ref == alt:
        return vid, None, 'Unsupported or identical alleles'
    name = chrom if chrom in genome else 'chr' + chrom
    if name not in genome:
        return vid, None, f'Chromosome {chrom} not in FASTA'
    if pos <= 2048 or pos + 2047 > len(genome[name]):
        return vid, None, 'Too close to chromosome boundary'
    seq = genome[name][pos - 2049:pos + 2047]
    if len(seq) != 4096:
        return vid, None, f'Expected 4096 bases, got {len(seq)}'
    if seq[2048] != ref:
        return vid, None, f'GRCh38 REF mismatch: {seq[2048]} vs {ref}'
    if set(seq) - set('ACGT'):
        return vid, None, 'Context contains ambiguous reference bases'
    return vid, (chrom, pos, ref, alt, seq), None


def worker(vid, row, prepared, key):
    chrom, pos, ref, alt, seq = prepared
    session = get_session(key)
    fref, falt, fd = score_logits(session, seq[:2048], ref, alt)
    rc_context = seq[2049:].translate(COMPLEMENT)[::-1]
    rref, ralt, rd = score_logits(session, rc_context, ref.translate(COMPLEMENT), alt.translate(COMPLEMENT))
    return {'Variant_ID': vid, 'Chromosome': chrom, 'Position': pos, 'Ref': ref, 'Alt': alt,
            'Element': row.get('Element', ''), 'MPRA_Value': row.get('MPRA_Value', row.get('Value', '')),
            'P_Value': row.get('P_Value', row.get('P-Value', '')), 'GRCh38_REF': seq[2048],
            'Evo2_Forward_REF_Logit': fref, 'Evo2_Forward_ALT_Logit': falt, 'Evo2_Forward': fd,
            'Evo2_Reverse_REF_Logit': rref, 'Evo2_Reverse_ALT_Logit': ralt, 'Evo2_Reverse': rd,
            'Evo2_Mean': (fd + rd) / 2, 'Timestamp': datetime.now(timezone.utc).isoformat()}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--input', required=True)
    p.add_argument('--fasta', required=True)
    p.add_argument('--output', required=True)
    p.add_argument('--errors', required=True)
    p.add_argument('--limit', type=int, default=0)
    p.add_argument('--workers', type=int, default=3)
    p.add_argument('--pause', type=float, default=0.0, help='Unused; retained for CLI compatibility')
    args = p.parse_args()
    if not 1 <= args.workers <= 16:
        p.error('--workers must be between 1 and 16')
    if os.path.abspath(args.output) == os.path.abspath(args.errors):
        p.error('Output and errors paths must differ')
    key = os.environ.get('NVIDIA_API_KEY')
    if not key:
        sys.exit('Missing NVIDIA_API_KEY environment variable')
    genome = Fasta(args.fasta, as_raw=True, sequence_always_upper=True)
    out, err = Path(args.output), Path(args.errors)
    out.parent.mkdir(parents=True, exist_ok=True)
    err.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if out.exists() and out.stat().st_size:
        with out.open(newline='') as f:
            done = {r['Variant_ID'] for r in csv.DictReader(f) if r.get('Variant_ID')}
    print(f'Resuming with {len(done)} completed variants; workers={args.workers}', flush=True)
    success = failures = attempted = 0
    seen = set()
    pending = {}
    max_pending = args.workers * 2
    with open(args.input, newline='') as fin, out.open('a', newline='') as fout, err.open('a', newline='') as ferr:
        reader = csv.DictReader(fin)
        if not reader.fieldnames or not {'Chromosome', 'Position', 'Ref', 'Alt'}.issubset(reader.fieldnames):
            sys.exit('Input needs Chromosome,Position,Ref,Alt columns')
        writer = csv.DictWriter(fout, fieldnames=FIELDS)
        errors = csv.DictWriter(ferr, fieldnames=['Variant_ID', 'Error', 'Timestamp'])
        if fout.tell() == 0:
            writer.writeheader(); fout.flush()
        if ferr.tell() == 0:
            errors.writeheader(); ferr.flush()

        def record_error(vid, e):
            nonlocal failures
            errors.writerow({'Variant_ID': vid, 'Error': str(e), 'Timestamp': datetime.now(timezone.utc).isoformat()})
            ferr.flush(); os.fsync(ferr.fileno())
            failures += 1
            print(f'ERROR {vid}: {e}', flush=True)
            if 'authentication/authorization' in str(e):
                STOP.set()

        def drain(block=False):
            nonlocal success
            if not pending:
                return
            completed, _ = wait(pending, return_when=FIRST_COMPLETED if block else FIRST_COMPLETED, timeout=None if block else 0)
            for future in completed:
                vid = pending.pop(future)
                try:
                    result = future.result()
                    writer.writerow(result)
                    fout.flush(); os.fsync(fout.fileno())
                    done.add(vid)
                    success += 1
                    print(f'SAVED {vid}: mean={result["Evo2_Mean"]:.6f}', flush=True)
                except Exception as e:
                    record_error(vid, e)

        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            for row in reader:
                if STOP.is_set():
                    break
                try:
                    chrom = normalize_chrom(row['Chromosome'])
                    pos = int(float(row['Position']))
                    ref, alt = row['Ref'].strip().upper(), row['Alt'].strip().upper()
                    vid = f'chr{chrom}:{pos}:{ref}>{alt}'
                except (ValueError, KeyError, AttributeError):
                    continue
                if vid in done or vid in seen:
                    continue
                seen.add(vid)
                if len(ref) != 1 or len(alt) != 1 or ref not in TOKENS or alt not in TOKENS or ref == alt:
                    continue
                if args.limit and attempted >= args.limit:
                    break
                attempted += 1
                try:
                    _, prepared, prep_error = prepare_variant(row, genome)
                    if prep_error:
                        record_error(vid, prep_error)
                        continue
                    future = pool.submit(worker, vid, row.copy(), prepared, key)
                    pending[future] = vid
                except Exception as e:
                    record_error(vid, e)
                while len(pending) >= max_pending and not STOP.is_set():
                    drain(block=True)
                drain(block=False)
            while pending:
                drain(block=True)
    print(f'Finished: {success} saved, {failures} errors, {len(done)} total completed in checkpoint', flush=True)


if __name__ == '__main__':
    main()
