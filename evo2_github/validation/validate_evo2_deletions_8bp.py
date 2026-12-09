import os
import math
import time
import random
import requests
import pandas as pd
from pyfaidx import Fasta

URL = "https://health.api.nvidia.com/v1/biology/arc/evo2-40b/generate"
TOKENS = {"A": 65, "C": 67, "G": 71, "T": 84}
COMP = str.maketrans("ACGT", "TGCA")

N_BASES = 8
CONTEXT_LENGTH = 2048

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

def next_logprob(context, target):
    payload = {
        "sequence": context,
        "num_tokens": 1,
        "top_k": 4,
        "enable_logits": True
    }

    for attempt in range(7):
        try:
            response = session.post(
                URL, json=payload, timeout=150
            )

            if response.status_code in (401, 403):
                raise RuntimeError(
                    f"Authentication error: {response.status_code}"
                )

            if response.status_code == 429 or response.status_code >= 500:
                if attempt < 6:
                    time.sleep(min(120, 2 ** attempt + random.random()))
                    continue

            response.raise_for_status()

            logits = response.json()["logits"][0]
            values = [float(x) for x in logits]

            if len(values) <= 84 or not all(
                math.isfinite(x) for x in values
            ):
                raise ValueError("Invalid logits")

            maximum = max(values)
            log_z = maximum + math.log(
                sum(math.exp(x - maximum) for x in values)
            )

            return values[TOKENS[target]] - log_z

        except (requests.RequestException, ValueError, KeyError, IndexError):
            if attempt == 6:
                raise
            time.sleep(min(120, 2 ** attempt + random.random()))

    raise RuntimeError("API retries exhausted")


def sequence_logprob(context, target_sequence):
    total = 0.0

    for base in target_sequence:
        total += next_logprob(context, base)
        context = (context + base)[-CONTEXT_LENGTH:]

    return total


def score_direction(reference_context, deletion_context, target):
    reference_score = sequence_logprob(reference_context, target)
    deletion_score = sequence_logprob(deletion_context, target)

    return deletion_score - reference_score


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

    # Reference base is at index 2048
    seq = str(genome[name][pos - 2049:pos + 2049])

    if len(seq) != 4098 or seq[2048] != ref:
        raise ValueError(f"Reference mismatch: chr{chrom}:{pos}")

    if set(seq) - set("ACGT"):
        raise ValueError(f"Ambiguous sequence: chr{chrom}:{pos}")

    # Forward: downstream of deleted nucleotide
    f_target = seq[2049:2049 + N_BASES]
    f_reference = seq[:2049]
    f_deletion = seq[:2048]

    forward = score_direction(
        f_reference, f_deletion, f_target
    )

    # Reverse: upstream of deleted nucleotide
    rc = seq.translate(COMP)[::-1]

    # The deleted nucleotide is at rc index 2049.
    r_target = rc[2050:2050 + N_BASES]
    r_reference = rc[:2050]
    r_deletion = rc[:2049]

    reverse = score_direction(
        r_reference, r_deletion, r_target
    )

    result = {
        "Variant_ID": f"chr{chrom}:{pos}:{ref}>-",
        "Forward_8bp": forward,
        "Reverse_8bp": reverse,
        "Deletion_8bp_Mean": (forward + reverse) / 2
    }

    results.append(result)
    print(result, flush=True)

pd.DataFrame(results).to_csv(
    "results/evo2_deletion_validation_8bp.csv",
    index=False
)

print("\nEight-base validation complete.")
