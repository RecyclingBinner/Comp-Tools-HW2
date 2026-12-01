import pandas as pd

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
