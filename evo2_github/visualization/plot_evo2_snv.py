
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

ROOT = Path("/data/upadhyayullava/evo2")
FILE = ROOT / "evo2_results/all_scores/evo2_complete_scores.csv"
OUT = ROOT / "evo2_results/plots/snv"
OUT.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(FILE)
print("Rows:", len(df))
print("Columns:", df.columns.tolist())

# Identify signed Evo2 score column
candidates = ["Evo2_Mean", "evo2_mean", "mean_score", "evo2_score"]
score_col = next((c for c in candidates if c in df.columns), None)

if score_col is None:
    raise ValueError("Evo2 score column not found. Check printed columns.")

df["score"] = pd.to_numeric(df[score_col], errors="coerce")
df = df.dropna(subset=["score"]).copy()

# If a signed score is present, use its magnitude for effect-size plots.
df["magnitude"] = df["score"].abs()

sns.set_theme(style="whitegrid", context="talk")

def save(filename):
    plt.tight_layout()
    plt.savefig(OUT / filename, dpi=300, bbox_inches="tight")
    plt.close()
    print("Saved:", filename)

# 1. Signed score distribution
plt.figure(figsize=(11, 7))
sns.histplot(df["score"], bins=70, kde=True)
plt.axvline(0, color="black", linestyle="--", alpha=0.6)
plt.xlabel("Evo2 score")
plt.ylabel("SNV count")
plt.title("Distribution of Evo2 SNV Scores")
save("01_signed_score_distribution.png")

# 2. Absolute score distribution
plt.figure(figsize=(11, 7))
sns.histplot(df["magnitude"], bins=70, kde=True)
plt.xlabel("Absolute Evo2 Score")
plt.ylabel("SNV count")
plt.title("Distribution of Absolute Evo2 SNV Scores")
save("02_absolute_score_distribution.png")

# 3. Forward vs reverse-complement score
forward_candidates = [
    "Evo2_Forward", "forward_score", "Forward"
]
reverse_candidates = [
    "Evo2_Reverse", "reverse_score", "Reverse"
]

forward = next((c for c in forward_candidates if c in df.columns), None)
reverse = next((c for c in reverse_candidates if c in df.columns), None)

if forward and reverse:
    x = pd.to_numeric(df[forward], errors="coerce")
    y = pd.to_numeric(df[reverse], errors="coerce")
    valid = x.notna() & y.notna()

    plt.figure(figsize=(9, 8))
    plt.hexbin(x[valid], y[valid], gridsize=55,
               mincnt=1, bins="log", cmap="viridis")
    plt.colorbar(label="log10 SNV count")
    plt.xlabel("Forward score")
    plt.ylabel("Reverse-complement score")
    plt.title("Forward vs Reverse Evo2 Scores")
    save("03_forward_vs_reverse.png")
else:
    print("Skipping forward/reverse plot: columns unavailable.")

# 4. Score magnitude by chromosome
chrom_col = next(
    (c for c in ["Chromosome", "chrom", "chr"] if c in df.columns),
    None
)

if chrom_col:
    chrom = df[chrom_col].astype(str).str.replace(
        r"^chr", "", regex=True, case=False
    )
    df["chromosome"] = chrom

    order = [str(i) for i in range(1, 23)] + ["X", "Y"]
    order = [c for c in order if c in df["chromosome"].values]

    plt.figure(figsize=(15, 7))
    sns.boxplot(
        data=df[df["chromosome"].isin(order)],
        x="chromosome",
        y="magnitude",
        order=order,
        showfliers=False
    )
    plt.xlabel("Chromosome")
    plt.ylabel("|Evo2 Score|")
    plt.title("Evo2 SNV Score Magnitude by Chromosome")
    save("04_scores_by_chromosome.png")
else:
    print("Skipping chromosome plot: column unavailable.")

# 5. Top 25 SNVs by score magnitude
top = df.nlargest(25, "magnitude").copy()

if {"Chromosome", "Position", "Ref", "Alt"}.issubset(top.columns):
    top["Variant"] = (
        top["Chromosome"].astype(str) + ":" +
        top["Position"].astype(str) + " " +
        top["Ref"].astype(str) + ">" +
        top["Alt"].astype(str)
    )
elif "Variant_ID" in top:
    top["Variant"] = top["Variant_ID"].astype(str)
else:
    top["Variant"] = top.index.astype(str)

plt.figure(figsize=(12, 10))
sns.barplot(data=top, x="magnitude", y="Variant", color="steelblue")
plt.xlabel("|Evo2 Score|")
plt.ylabel("SNV")
plt.title("Top 25 Highest-Magnitude Evo2 SNVs")
save("05_top_25_snvs.png")

top.to_csv(OUT / "top_25_snvs.csv", index=False)

# 6. Score magnitude percentiles
percentiles = [0, 25, 50, 75, 90, 95, 99, 100]
values = np.percentile(df["magnitude"], percentiles)

plt.figure(figsize=(10, 6))
plt.plot(percentiles, values, marker="o")
plt.xlabel("Percentile")
plt.ylabel("|Evo2 Score|")
plt.title("Evo2 SNV Score Magnitude Percentiles")

save("06_score_percentiles.png")

# Summary statistics
summary = pd.DataFrame({
    "Metric": [
        "Scored SNVs", "Mean score", "Median score",
        "Mean magnitude", "Median magnitude",
        "90th percentile magnitude", "99th percentile magnitude"
    ],
    "Value": [
        len(df),
        df["score"].mean(),
        df["score"].median(),
        df["magnitude"].mean(),
        df["magnitude"].median(),
        df["magnitude"].quantile(.90),
        df["magnitude"].quantile(.99)
    ]
})
summary.to_csv(OUT / "snv_summary_statistics.csv", index=False)

print("\nDONE. All available SNV plots saved to:")
print(OUT)


print(OUT)

