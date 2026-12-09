import os
import csv
import math
import time
import random
import threading
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd
import requests
from pyfaidx import Fasta

URL = "https://health.api.nvidia.com/v1/biology/arc/evo2-40b/generate"
FASTA = "/data/upadhyayullava/evo2/reference/hg38.fa"
INPUT = "results/evo2_deletions_to_score.csv"
OUTPUT = "results/evo2_deletions_8bp_checkpoint.csv"
ERRORS = "results/evo2_deletions_8bp_errors.csv"

TOKENS = {"A": 65, "C": 67, "G": 71, "T": 84}
COMP = str.maketrans("ACGT", "TGCA")
N_BASES = 8
CONTEXT_LENGTH = 2048

FIELDS = [
    "Variant_ID", "Chromosome", "Position", "Ref", "Alt",
    "Forward_8bp", "Reverse_8bp", "Evo2_Deletion_8bp_Mean"
]

local = threading.local()


def get_session():
    if not hasattr(local, "session"):
        key = os.environ.get("NVIDIA_API_KEY")
        if not key:
            raise RuntimeError("NVIDIA_API_KEY missing")

        s = requests.Session()
        s.headers.update({
            "Authorization": f"Bearer {key}",
            "Content-Type": "application/json",
            "Accept": "application/json"
        })
        local.session = s

    return local.session


def next_logprob(context, target):
    payload = {
        "sequence": context,
        "num_tokens": 1,
        "top_k": 4,
        "enable_logits": True
    }

    for attempt in range(10):
        try:
            r = get_session().post(
                URL, json=payload, timeout=180
            )

            if r.status_code in (401, 403):
                raise RuntimeError(
                    f"Authentication failure: {r.status_code}"
                )

            if r.status_code == 422:
                raise RuntimeError(
                    f"Unprocessable sequence (422): {r.text[:200]}"
                )

            if r.status_code == 429 or r.status_code >= 500:
                delay = min(
                    180, 2 ** min(attempt + 2, 7)
                ) + random.uniform(0, 3)
                time.sleep(delay)
                continue

            r.raise_for_status()

            values = [
                float(v) for v in r.json()["logits"][0]
            ]

            if len(values) <= 84:
                raise ValueError("Incomplete logits")

            if not all(math.isfinite(v) for v in values):
                raise ValueError("Nonfinite logits")

            m = max(values)
            log_z = m + math.log(
                sum(math.exp(v - m) for v in values)
            )

            return values[TOKENS[target]] - log_z

        except (requests.RequestException, ValueError,
                KeyError, IndexError, TypeError):
            if attempt == 9:
                raise
            time.sleep(
                min(120, 2 ** min(attempt, 6))
                + random.uniform(0, 2)
            )

    raise RuntimeError("API retries exhausted")


def sequence_logprob(context, target):
    total = 0.0

    for base in target:
        total += next_logprob(context, base)
        context = (context + base)[-CONTEXT_LENGTH:]

    return total


def score_direction(ref_context, del_context, target):
    return (
        sequence_logprob(del_context, target)
        - sequence_logprob(ref_context, target)
    )


def score_variant(item):
    chrom, pos, ref, seq = item
    vid = f"chr{chrom}:{pos}:{ref}>-"

    # Forward orientation
    f_target = seq[2049:2057]
    f_ref = seq[:2049]
    f_del = seq[:2048]

    forward = score_direction(f_ref, f_del, f_target)

    # Reverse-complement orientation
    rc = seq.translate(COMP)[::-1]

    r_target = rc[2050:2058]
    r_ref = rc[:2050]
    r_del = rc[:2049]

    reverse = score_direction(r_ref, r_del, r_target)

    return {
        "Variant_ID": vid,
        "Chromosome": f"chr{chrom}",
        "Position": pos,
        "Ref": ref,
        "Alt": "-",
        "Forward_8bp": forward,
        "Reverse_8bp": reverse,
        "Evo2_Deletion_8bp_Mean": (
            forward + reverse
        ) / 2
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=16)
    args = parser.parse_args()

    if not 1 <= args.workers <= 32:
        parser.error("Workers must be between 1 and 32")

    if not os.environ.get("NVIDIA_API_KEY"):
        raise RuntimeError("NVIDIA_API_KEY missing")

    genome = Fasta(
        FASTA,
        as_raw=True,
        sequence_always_upper=True
    )

    df = pd.read_csv(INPUT, low_memory=False)

    completed = set()

    if os.path.exists(OUTPUT):
        previous = pd.read_csv(OUTPUT)
        if "Variant_ID" in previous.columns:
            completed = set(
                previous["Variant_ID"].dropna().astype(str)
            )

    print(f"Input variants: {len(df)}", flush=True)
    print(f"Already completed: {len(completed)}", flush=True)
    print(f"Workers: {args.workers}", flush=True)

    tasks = []
    seen = set()

    for _, row in df.iterrows():
        chrom = str(row["Chromosome"]).removeprefix("chr")
        chrom = chrom.removesuffix(".0")
        pos = int(float(row["Position"]))
        ref = str(row["Ref"]).upper()
        alt = str(row["Alt"]).strip()

        vid = f"chr{chrom}:{pos}:{ref}>-"

        if vid in completed or vid in seen:
            continue

        seen.add(vid)

        try:
            if ref not in TOKENS or alt != "-":
                raise ValueError("Not a single-base deletion")

            name = chrom if chrom in genome else "chr" + chrom

            seq = str(
                genome[name][pos - 2049:pos + 2049]
            )

            if len(seq) != 4098 or seq[2048] != ref:
                raise ValueError("Reference mismatch or edge")

            if set(seq) - set("ACGT"):
                raise ValueError("Ambiguous reference sequence")

            tasks.append((chrom, pos, ref, seq))

        except Exception as e:
            with open(ERRORS, "a", newline="") as f:
                writer = csv.writer(f)
                if f.tell() == 0:
                    writer.writerow(["Variant_ID", "Error"])
                writer.writerow([vid, str(e)])

    print(f"Remaining valid variants: {len(tasks)}",
          flush=True)

    start = time.time()
    successes = 0
    failures = 0

    with open(OUTPUT, "a", newline="", buffering=1) as out:
        writer = csv.DictWriter(out, fieldnames=FIELDS)

        if out.tell() == 0:
            writer.writeheader()

        with ThreadPoolExecutor(
            max_workers=args.workers
        ) as executor:

            futures = {
                executor.submit(score_variant, task):
                task
                for task in tasks
            }

            for future in as_completed(futures):
                task = futures[future]
                chrom, pos, ref, _ = task
                vid = f"chr{chrom}:{pos}:{ref}>-"

                try:
                    result = future.result()
                    writer.writerow(result)
                    out.flush()
                    successes += 1

                except Exception as e:
                    failures += 1
                    with open(ERRORS, "a", newline="") as f:
                        ew = csv.writer(f)
                        if f.tell() == 0:
                            ew.writerow(["Variant_ID", "Error"])
                        ew.writerow([vid, str(e)])

                done = successes + failures

                if done % 25 == 0 or done == len(tasks):
                    elapsed = time.time() - start
                    rate = successes / elapsed if elapsed else 0
                    remaining = len(tasks) - done

                    print(
                        f"Processed={done}/{len(tasks)} "
                        f"Success={successes} "
                        f"Errors={failures} "
                        f"Rate={rate:.4f} variants/sec "
                        f"Remaining={remaining}",
                        flush=True
                    )

    print("FULL RUN FINISHED", flush=True)
    print(f"New successes: {successes}", flush=True)
    print(f"New errors: {failures}", flush=True)
    print(f"Output: {OUTPUT}", flush=True)


if __name__ == "__main__":
    main()
