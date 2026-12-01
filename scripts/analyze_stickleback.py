import pandas as pd

df = pd.read_csv("data/Stickle_RNAseq.tsv", sep="\t")
print(df.shape)
print(df.columns[:6].tolist())
print(df.iloc[:5, :8])
long = df.melt(
    id_vars=["Individual", "Genotype", "Microbiota", "Geno&Micro"],
    var_name="gene",
    value_name="count",
)
print(long.shape)
print(long.head())
