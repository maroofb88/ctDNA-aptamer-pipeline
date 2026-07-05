from collections import Counter
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import fdrcorrection
import pandas as pd

def read_fasta(path):
    seqs = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line.startswith(">") and line:
                seqs.append(line.upper())
    return seqs

tumor_seqs = read_fasta("results/sequences_tumor_all4_100k.fasta")
healthy_seqs = read_fasta("results/sequences_healthy_100k.fasta")
print(f"Tumor: {len(tumor_seqs)}, Healthy: {len(healthy_seqs)}")

results = []
for k in range(4, 9):
    tumor_kmers = Counter()
    healthy_kmers = Counter()
    for seq in tumor_seqs:
        for i in range(len(seq)-k+1):
            tumor_kmers[seq[i:i+k]] += 1
    for seq in healthy_seqs:
        for i in range(len(seq)-k+1):
            healthy_kmers[seq[i:i+k]] += 1
    all_kmers = set(tumor_kmers.keys()) | set(healthy_kmers.keys())
    for kmer in all_kmers:
        t = tumor_kmers[kmer]
        h = healthy_kmers[kmer]
        table = [[t, len(tumor_seqs)-t],[h, len(healthy_seqs)-h]]
        _, p = fisher_exact(table, alternative='greater')
        results.append({"k": k, "motif": kmer, "tumor_count": t, "healthy_count": h, "pvalue": p})

df = pd.DataFrame(results)
_, df["qvalue"] = fdrcorrection(df["pvalue"], alpha=0.05)
df["fold_enrichment"] = (df["tumor_count"]/len(tumor_seqs)) / (df["healthy_count"]/len(healthy_seqs))
df = df[df["fold_enrichment"] > 1.5][df["qvalue"] < 0.05]
df = df.sort_values("fold_enrichment", ascending=False).reset_index(drop=True)
df.insert(0, "rank", range(1, len(df)+1))
df.to_csv("results/ranked_motifs_100k.csv", index=False)
print(f"Significant motifs: {len(df)}")
print(df.head(20).to_string())
