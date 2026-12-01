import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

df = pd.read_csv("data/Stickle_RNAseq.tsv", sep="\t")
print(df.shape)
print(df.columns[:6].tolist())
long = df.melt(
    id_vars=["Individual", "Genotype", "Microbiota", "Geno&Micro"],
    var_name="gene",
    value_name="count",
)
print(long.head())

gene_means = long.groupby("gene")["count"].mean().sort_values()
zero_frac = long.groupby("gene")["count"].apply(lambda x: (x == 0).mean())
my_genes = gene_means.head(4).index.tolist()

print(zero_frac[gene_means.head(10).index])
print(gene_means.head(10))
print(my_genes)

four = long[long["gene"].isin(my_genes)]
summary = (
    four.groupby(["gene", "Genotype", "Microbiota"])["count"]
    .agg(["mean", "median", "std"])
    .reset_index()
)
print(summary)
summary.to_csv("results/summary_four_genes.csv", index=False)

mean_var = (
    long.groupby("gene")["count"]
    .agg(["mean", "var"])
    .reset_index()
)
print(mean_var.shape)
print(mean_var.describe())
print("genes with zero mean or variance:", ((mean_var["mean"] == 0) | (mean_var["var"] == 0)).sum())
mean_var.to_csv("results/gene_mean_variance.csv", index=False)

#Fig1
groups = sorted(four["Geno&Micro"].unique())      # convA, convB, monoA, monoB
rng = np.random.default_rng(1)                     # fixed seed so jitter is identical every run

fig, axes = plt.subplots(1, 4, figsize=(12, 3.5))
for ax, g in zip(axes, my_genes):
    sub = four[four["gene"] == g]
    data = [sub.loc[sub["Geno&Micro"] == grp, "count"] for grp in groups]
    ax.violinplot(data, positions=range(len(groups)), showextrema=False)
    for i, d in enumerate(data):
        x = i + rng.uniform(-0.12, 0.12, len(d))
        ax.scatter(x, d, s=8, color="black", alpha=0.6)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(groups)
    ax.set_title(g)
axes[0].set_ylabel("count")
fig.tight_layout()
fig.savefig("results/four_genes_violin.svg", metadata={"Date": None})
fig.savefig("results/four_genes_violin.png", dpi=300)
plt.close(fig)

#Fig2
fig, ax = plt.subplots(figsize=(5, 5))
ax.scatter(mean_var["mean"], mean_var["var"], s=8, alpha=0.5)
lims = [mean_var["mean"].min(), mean_var["mean"].max()]
ax.plot(lims, lims, color="red", label="variance = mean (Poisson)")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("mean count")
ax.set_ylabel("variance")
ax.legend()
fig.tight_layout()
fig.savefig("results/mean_variance.svg", metadata={"Date": None})
fig.savefig("results/mean_variance.png", dpi=300)
plt.close(fig)
