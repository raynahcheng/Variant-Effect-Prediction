import os
import math
import requests
import pandas as pd
from pyfaidx import Fasta

URL = "https://health.api.nvidia.com/v1/biology/arc/evo2-40b/generate"
TOKENS = {"A": 65, "C": 67, "G": 71, "T": 84}
COMP = str.maketrans("ACGT", "TGCA")

key = os.environ.get("NVIDIA_API_KEY")
if not key:
    raise SystemExit("NVIDIA_API_KEY is not set")

genome = Fasta(
    "/data/upadhyayullava/evo2/reference/hg38.fa",
    as_raw=True,
    sequence_always_upper=True
)

session = requests.Session()
session.headers.update({
    "Authorization": f"Bearer {key}",
    "Content-Type": "application/json",
    "Accept": "application/json"
})

def log_probability(context, target):
    payload = {
        "sequence": context,
        "num_tokens": 1,
        "top_k": 4,
        "enable_logits": True
    }

    r = session.post(URL, json=payload, timeout=150)
    r.raise_for_status()

    logits = r.json()["logits"][0]

    if len(logits) <= max(TOKENS.values()):
        raise ValueError("Incomplete logit vector")

    # Normalize over all returned vocabulary logits
    values = [float(x) for x in logits]

    if not all(math.isfinite(x) for x in values):
        raise ValueError("Nonfinite logits")

    maximum = max(values)
    log_z = maximum + math.log(
        sum(math.exp(x - maximum) for x in values)
    )

    return values[TOKENS[target]] - log_z

df = pd.read_csv(
    "results/evo2_deletions_to_score.csv",
    low_memory=False
).head(5)

results = []

for _, row in df.iterrows():
    chrom = str(row["Chromosome"]).removeprefix("chr").removesuffix(".0")
    pos = int(row["Position"])
    ref = str(row["Ref"]).upper()
    name = chrom if chrom in genome else "chr" + chrom

    if name not in genome:
        raise ValueError(f"Missing chromosome {chrom}")

    seq = str(genome[name][pos - 2049:pos + 2047])

    if len(seq) != 4096 or seq[2048] != ref:
        raise ValueError(f"Reference mismatch at chr{chrom}:{pos}")

    if set(seq) - set("ACGT"):
        raise ValueError(f"Ambiguous sequence at chr{chrom}:{pos}")

    # Forward: predict the same downstream nucleotide
    target_f = seq[2049]
    ref_context_f = seq[:2049]
    del_context_f = seq[:2048]

    f_ref = log_probability(ref_context_f, target_f)
    f_del = log_probability(del_context_f, target_f)
    f_delta = f_del - f_ref

    # Reverse: predict the same upstream nucleotide
    rc = seq.translate(COMP)[::-1]
    target_r = rc[2048]
    ref_context_r = rc[:2048]
    del_context_r = rc[:2047]

    r_ref = log_probability(ref_context_r, target_r)
    r_del = log_probability(del_context_r, target_r)
    r_delta = r_del - r_ref

    result = {
        "Variant_ID": f"chr{chrom}:{pos}:{ref}>-",
        "Forward_Delta": f_delta,
        "Reverse_Delta": r_delta,
        "Deletion_Proxy_Mean": (f_delta + r_delta) / 2
    }

    results.append(result)
    print(result, flush=True)

pd.DataFrame(results).to_csv(
    "results/evo2_deletion_validation_5.csv",
    index=False
)

print("\nFive-deletion validation complete.")
