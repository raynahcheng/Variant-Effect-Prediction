#!/usr/bin/env python3
"""
CADD pipeline for the conservation MPRA variants.

Two steps, run in this order (CADD itself is run on the website in between):

  1. python cadd_pipeline.py vcf  --csv-dir DIR --out-dir DIR
       Converts the four conservation CSVs into four VCFs (GRCh38) for CADD.

  2. Upload each VCF to https://cadd.gs.washington.edu/score (GRCh38-v1.7)
     and download the four result .tsv.gz files.

  3. python cadd_pipeline.py join --table variants_alphagenome.tsv --cadd-dir DIR --out FILE
       Adds CADD_raw_score and CADD_PHRED columns to the variant table, keeping row order.

Requires Python 3 and pandas.
"""
import argparse
import os
import pandas as pd

# ---- file names: edit these if yours differ ---------------------------------
CSV_FILES = {
    'apes':       'conservation_all_apes__1_.csv',
    'great_apes': 'conservation_all_great_apes__2_.csv',
    'mammals':    'conservation_all_mammals__1_.csv',
    'primates':   'conservation_all_primates__1_.csv',
}
CADD_FILES = [
    'CADD_conservation_apes_tsv.gz',
    'CADD_conservation_great_apes_tsv.gz',
    'CADD_conservation_primates_tsv.gz',
    'CADD_conserved_mammals_tsv.gz',
]
CHROM_ORDER = {str(i): i for i in range(1, 23)}
CHROM_ORDER.update({'X': 23, 'Y': 24})


def build_refmap(frames):
    """(chrom, pos) -> reference base, taken from the Ref column of every input row."""
    refmap, conflicts = {}, 0
    for df in frames:
        for c, p, r in zip(df.Chromosome, df.Position, df.Ref):
            if (c, p) in refmap and refmap[(c, p)] != r:
                conflicts += 1
            refmap[(c, p)] = r
    return refmap, conflicts


def vcf_key(c, p, r, a, refmap):
    """
    Return (chrom, pos, REF, ALT, anchor) in VCF form.
    Substitutions pass through. A deletion (Alt '-') becomes reference-anchored:
    preceding base as anchor (POS-1, REF=anchor+deleted, ALT=anchor); if the
    preceding base is unknown (first base of a region), use the following base
    (POS, REF=deleted+next, ALT=next). Returns anchor in {'snv','left','right',None}.
    """
    if a != '-':
        return (c, p, r, a), 'snv'
    if (c, p - 1) in refmap:
        b = refmap[(c, p - 1)]
        return (c, p - 1, b + r, b), 'left'
    if (c, p + 1) in refmap:
        b = refmap[(c, p + 1)]
        return (c, p, r + b, b), 'right'
    return None, None


# ---------------------------------------------------------------------------
def cmd_vcf(args):
    os.makedirs(args.out_dir, exist_ok=True)
    dfs = {k: pd.read_csv(os.path.join(args.csv_dir, v), keep_default_na=False,
                          dtype={'Chromosome': str})
           for k, v in CSV_FILES.items()}
    refmap, conflicts = build_refmap(dfs.values())
    print('ref positions known:', len(refmap), 'conflicts:', conflicts)

    header = ['##fileformat=VCFv4.2',
              '##reference=GRCh38 (assumed; see notes)',
              '##source=converted from MPRA conservation CSV',
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO']
    for name, df in dfs.items():
        records, counts = set(), {'left': 0, 'right': 0, None: 0}
        for c, p, r, a in zip(df.Chromosome, df.Position, df.Ref, df.Alt):
            key, how = vcf_key(c, p, r, a, refmap)
            if key:
                records.add(key)
            if how != 'snv':
                counts[how] += 1
        rows = sorted(records, key=lambda x: (CHROM_ORDER[x[0]], x[1], x[2], x[3]))
        with open(os.path.join(args.out_dir, f'{name}.vcf'), 'w') as f:
            f.write('\n'.join(header) + '\n')
            for c, p, r, a in rows:
                f.write(f'{c}\t{p}\t.\t{r}\t{a}\t.\t.\t.\n')
        print(f'{name}: {len(df)} input rows -> {len(rows)} unique VCF records | '
              f"deletions anchored left/right/failed: {counts['left']} {counts['right']} {counts[None]}")


# ---------------------------------------------------------------------------
def cmd_join(args):
    ag = pd.read_csv(args.table, sep='\t', dtype=str, keep_default_na=False)
    ag['Pos'] = ag.Position.astype(int)

    # CADD results: line 1 is a '##' comment, line 2 is the header ('#Chrom ...')
    parts = []
    for f in CADD_FILES:
        d = pd.read_csv(os.path.join(args.cadd_dir, f), sep='\t', skiprows=1,
                        dtype=str, keep_default_na=False)
        d.columns = [c.lstrip('#') for c in d.columns]
        parts.append(d[['Chrom', 'Pos', 'Ref', 'Alt', 'RawScore', 'PHRED']])
    cadd = pd.concat(parts)
    cadd['Pos'] = cadd.Pos.astype(int)

    # identical variants must carry identical scores (annotated files repeat rows per transcript)
    g = cadd.groupby(['Chrom', 'Pos', 'Ref', 'Alt']).agg(nraw=('RawScore', 'nunique'),
                                                         nph=('PHRED', 'nunique'))
    print('distinct CADD variants:', len(g),
          '| inconsistent scores:', ((g.nraw > 1) | (g.nph > 1)).sum())
    cadd = cadd.drop_duplicates(['Chrom', 'Pos', 'Ref', 'Alt'])
    cadd = cadd.rename(columns={'Chrom': 'k_Chrom', 'Pos': 'k_Pos',
                                'Ref': 'k_Ref', 'Alt': 'k_Alt'})

    # VCF-style key for every table row (same rule as the vcf step)
    refmap = {(c, p): r for c, p, r in zip(ag.Chromosome, ag.Pos, ag.Ref)}
    keys = [vcf_key(c, p, r, a, refmap)[0] or (c, p, r, a)
            for c, p, r, a in zip(ag.Chromosome, ag.Pos, ag.Ref, ag.Alt)]
    k = pd.DataFrame(keys, columns=['k_Chrom', 'k_Pos', 'k_Ref', 'k_Alt'])
    ag = pd.concat([ag.reset_index(drop=True), k], axis=1)

    # many-to-one left join; row order must not change
    out = ag.merge(cadd, on=['k_Chrom', 'k_Pos', 'k_Ref', 'k_Alt'], how='left', validate='m:1')
    assert (out.Position.values == ag.Position.values).all()
    assert (out.Alt.values == ag.Alt.values).all()

    out = out.drop(columns=[c for c in out.columns if c.startswith('k_')] + ['Pos'])
    out = out.rename(columns={'RawScore': 'CADD_raw_score', 'PHRED': 'CADD_PHRED'})
    out[['CADD_raw_score', 'CADD_PHRED']] = out[['CADD_raw_score', 'CADD_PHRED']].fillna('')
    out.to_csv(args.out, sep='\t', index=False)
    print(out.shape, '| rows without a CADD score:', (out.CADD_PHRED == '').sum())


# ---------------------------------------------------------------------------
if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)

    v = sub.add_parser('vcf', help='convert the conservation CSVs to VCFs for CADD')
    v.add_argument('--csv-dir', required=True)
    v.add_argument('--out-dir', required=True)
    v.set_defaults(func=cmd_vcf)

    j = sub.add_parser('join', help='add CADD scores to the variant table')
    j.add_argument('--table', required=True, help='variants_alphagenome.tsv')
    j.add_argument('--cadd-dir', required=True)
    j.add_argument('--out', required=True)
    j.set_defaults(func=cmd_join)

    a = ap.parse_args()
    a.func(a)
