
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import kendalltau
from sklearn.metrics import roc_curve, roc_auc_score

ROOT = Path("/data/upadhyayullava/evo2")
SNV_FILE = ROOT / "evo2_results/all_scores/evo2_complete_scores.csv"
MASTER_FILE = ROOT / "team_data/variants_alphagenome_with_CADD_with_AVI.tsv"
OUT = ROOT / "evo2_results/plots/snv/metrics"
OUT.mkdir(parents=True, exist_ok=True)

COLORS = {
    "Baseline": "#454545",
    "Mammals": "#6366F1",
    "Primates": "#F0523A",
    "Apes": "#00C99A",
    "Great Apes": "#A855F7",
}
GROUPS = list(COLORS)

plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": "#E5ECF6",
    "axes.grid": True,
    "grid.color": "white",
    "grid.linewidth": 1.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "font.size": 11,
    "savefig.dpi": 300,
})

def save(name):
    plt.savefig(OUT / name, bbox_inches="tight", dpi=300)
    plt.close()
    print("Saved:", name)

def clean_keys(frame):
    frame = frame.copy()
    frame["Chromosome"] = (
        frame["Chromosome"].astype(str)
        .str.replace(r"^chr", "", regex=True, case=False)
    )
    frame["Position"] = pd.to_numeric(
        frame["Position"], errors="coerce"
    )
    for c in ["Ref", "Alt"]:
        frame[c] = frame[c].astype(str).str.upper().str.strip()
    return frame

def group_data(frame, name):
    if name == "Baseline":
        return frame
    return frame[
        frame["conservation_level"].astype(str).str.lower()
        == name.lower()
    ]

def plot_roc(ax, frame, label, color, linestyle="-"):
    x = frame[["score", "significant"]].dropna()
    if len(x) < 3 or x["significant"].nunique() < 2:
        print("Skipping ROC:", label, "(insufficient classes)")
        return
    fpr, tpr, _ = roc_curve(x["significant"], x["score"])
    auc = roc_auc_score(x["significant"], x["score"])
    ax.plot(
        fpr, tpr, color=color, linestyle=linestyle,
        linewidth=2, label=f"{label} (AUC {auc:.3f})"
    )

def roc_axes(ax):
    ax.plot([0, 1], [0, 1], color="#888888",
            linestyle=":", label="Chance")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("False positive rate")
    ax.set_ylabel("True positive rate")

print("Loading data...")
master = clean_keys(pd.read_csv(MASTER_FILE, sep="\t"))
snv = clean_keys(pd.read_csv(SNV_FILE))

print("SNV columns:", snv.columns.tolist())

if "Evo2_Mean" not in snv:
    raise ValueError("Expected signed Evo2_Mean column in SNV file")

snv["score"] = pd.to_numeric(
    snv["Evo2_Mean"], errors="coerce"
).abs()

KEYS = ["Chromosome", "Position", "Ref", "Alt"]

# One Evo2 prediction per unique SNV.
scores = snv[KEYS + ["score"]].dropna(subset=KEYS)
conflicts = scores.groupby(KEYS)["score"].nunique()
if (conflicts > 1).any():
    raise ValueError("Conflicting scores for identical SNVs")
scores = scores.drop_duplicates(KEYS)

master = master.drop(columns=["score"], errors="ignore")
df = master.merge(scores, on=KEYS, how="left",
                  validate="many_to_one")

# Exclude deletions and other non-SNV variants.
df = df[
    df["Ref"].str.len().eq(1) &
    df["Alt"].str.len().eq(1) &
    df["Ref"].ne("-") &
    df["Alt"].ne("-")
].copy()

df["Value"] = pd.to_numeric(df["Value"], errors="coerce")
df["P-Value"] = pd.to_numeric(df["P-Value"], errors="coerce")
df["effect_magnitude"] = df["Value"].abs()
df["significant"] = df["P-Value"] < 1e-5

print("SNV observations:", len(df))
print("Matched Evo2 observations:", df["score"].notna().sum())

if df["score"].notna().any() is False:
    raise ValueError("No Evo2 scores matched. Check variant keys.")

# 1. ROC CURVES BY EVOLUTIONARY GROUP
fig, ax = plt.subplots(figsize=(12, 7))
for group in GROUPS:
    plot_roc(ax, group_data(df, group), group, COLORS[group])
roc_axes(ax)
ax.set_title(
    f"Evo2 ROC curves by evolutionary group (SNVs, n={len(df):,})"
)
ax.legend(loc="center left", bbox_to_anchor=(1.02, .5),
          frameon=False, fontsize=10)
save("01_evo2_roc_curves.png")

# 2. KENDALL'S TAU
rows = []
for group in GROUPS:
    x = group_data(df, group)[
        ["score", "effect_magnitude"]
    ].dropna()
    if len(x) >= 3:
        tau, p = kendalltau(
            x["score"], x["effect_magnitude"]
        )
        rows.append((group, tau, len(x)))

fig, ax = plt.subplots(figsize=(10, 6))
bars = ax.bar(
    [r[0] for r in rows],
    [r[1] for r in rows],
    color=[COLORS[r[0]] for r in rows]
)
ax.axhline(0, color="#777777", linewidth=1)
for bar, (_, value, n) in zip(bars, rows):
    if np.isfinite(value):
        ax.annotate(
            f"{value:.3f}",
            (bar.get_x() + bar.get_width()/2, value),
            xytext=(0, 5 if value >= 0 else -15),
            textcoords="offset points", ha="center"
        )
ax.set_ylabel("Kendall's tau vs |MPRA Value|")
ax.set_title("Evo2 Kendall's Tau by Evolutionary Group")
save("02_evo2_kendall_tau.png")

# 3. MEAN MODEL SCORE
rows = []
for group in GROUPS:
    x = group_data(df, group)["score"].dropna()
    if len(x):
        rows.append((group, x.mean(), len(x)))

fig, ax = plt.subplots(figsize=(10, 6))
bars = ax.bar(
    [r[0] for r in rows],
    [r[1] for r in rows],
    color=[COLORS[r[0]] for r in rows]
)
for bar, (_, value, n) in zip(bars, rows):
    ax.text(
        bar.get_x() + bar.get_width()/2,
        value, f"{value:.3f}",
        ha="center", va="bottom"
    )
ax.set_ylabel("Mean |Evo2 Alt-Ref Score|")
ax.set_title("Mean Evo2 Score by Evolutionary Group")
save("03_evo2_mean_score.png")

# 4. TE VS NON-TE ROC
df["TE_Group"] = np.where(
    df["te_status"].astype(str).str.upper().eq("TE"),
    "TE", "Non-TE"
)

fig, axes = plt.subplots(1, 2, figsize=(16, 6))
for ax, te_group in zip(axes, ["TE", "Non-TE"]):
    frame = df[df["TE_Group"] == te_group]
    for group in ["Baseline", "Mammals", "Primates"]:
        plot_roc(
            ax, group_data(frame, group),
            group, COLORS[group]
        )
    roc_axes(ax)
    ax.set_title(f"{te_group} (n={len(frame):,})")
    ax.legend(fontsize=9, loc="lower right")
fig.suptitle("Evo2 ROC: TE vs Non-TE (SNVs)")
save("04_evo2_te_vs_non_te.png")

# 5. GENE ELEMENT ROC
fig, axes = plt.subplots(2, 2, figsize=(15, 11))
genes = ["BCL11A", "IRF4", "SORT1"]

for ax, gene in zip(axes.flat, genes):
    frame = df[
        df["Element"].astype(str)
        .str.contains(gene, case=False, na=False)
    ]
    for group in GROUPS:
        plot_roc(
            ax, group_data(frame, group),
            group, COLORS[group]
        )
    roc_axes(ax)
    ax.set_title(f"{gene} (n={len(frame):,})")
    ax.legend(fontsize=8, loc="lower right")

axes.flat[-1].axis("off")
fig.suptitle("Evo2 ROC Curves by Gene Element (SNVs)")
save("05_evo2_gene_elements.png")

# Save summary metrics
pd.DataFrame(
    rows, columns=["Group", "Mean_Score", "N"]
).to_csv(OUT / "mean_scores.csv", index=False)

print("\nAll Evo2 SNV metric plots generated.")
print("Saved to:", OUT)
