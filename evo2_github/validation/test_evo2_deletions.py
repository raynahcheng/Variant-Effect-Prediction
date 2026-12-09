import os
import math
import requests
import pandas as pd
from pyfaidx import Fasta

URL = "https://health.api.nvidia.com/v1/biology/arc/evo2-40b/generate"
TOKENS = {"A": 65, "C": 67, "G": 71, "T": 84}

key = os.environ.get("NVIDIA_API_KEY")
if not key:
    raise SystemExit("NVIDIA_API_KEY is not set")

genome = Fasta(
    os.environ["FASTA_PATH"],
    as_raw=True,
    sequence_always_upper=True
)

df = pd.read_csv(
    "results/evo2_deletions_to_score.csv",
    low_memory=False
).head(5)

session = requests.Session()
session.headers.update({
    "Authorization": f"Bearer {key}",
    "Content-Type": "application/json",
    "Accept": "application/json"
})

for _, row in df.iterrows():
    chrom = str(row["Chromosome"]).removeprefix("chr")
    chrom = chrom.removesuffix(".0")
    pos = int(row["Position"])
    ref = str(row["Ref"]).upper()

    name = chrom if chrom in genome else "chr" + chrom
    if name not in genome:
        print("Missing chromosome:", chrom)
        continue

    # 1-based genomic position -> 0-based sequence index
    start = pos - 2049
    end = pos + 2047

    if start < 0 or end > len(genome[name]):
        print("Chromosome boundary:", chrom, pos)
        continue

    seq = str(genome[name][start:end])

    if len(seq) != 4096 or seq[2048] != ref:
        print("Reference mismatch:", chrom, pos)
        continue

    # Reference context contains the deleted base.
    reference_context = seq[:2049]

    # Deletion context skips that base.
    deletion_context = seq[:2048]

    # Same downstream nucleotide in both cases.
    target = seq[2049]

    if target not in TOKENS:
        print("Ambiguous target:", chrom, pos)
        continue

    def get_logit(context):
        payload = {
            "sequence": context,
            "num_tokens": 1,
            "top_k": 4,
            "enable_logits": True
        }

        response = session.post(
            URL, json=payload, timeout=150
        )
        response.raise_for_status()

        logits = response.json()["logits"][0]

        if len(logits) <= max(TOKENS.values()):
            raise ValueError("Incomplete logit vector")

        return float(logits[TOKENS[target]])

    try:
        ref_logit = get_logit(reference_context)
        del_logit = get_logit(deletion_context)

        print(
            f"chr{chrom}:{pos}:{ref}>- | "
            f"target={target} | "
            f"ref_logit={ref_logit:.6f} | "
            f"del_logit={del_logit:.6f} | "
            f"delta={del_logit-ref_logit:.6f}",
            flush=True
        )

    except Exception as exc:
        print(
            f"ERROR chr{chrom}:{pos}:{ref}>-: {exc}",
            flush=True
        )
