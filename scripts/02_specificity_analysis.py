
from collections import Counter

from scipy.stats import fisher_exact

from statsmodels.stats.multitest import fdrcorrection

import pandas as pd

def read_fasta(path):

    seqs = []

    with open(path) as f:

        for line in f:

            line = line.strip()

            if not line.startswith(">"):

                seqs.append(line.upper())

    return seqs

tumor_seqs = read_fasta("results/sequences_tumor_100k.fasta")

healthy_seqs = read_fasta("results/sequences_healthy_100k.fasta")

print(f"Tumor sequences: {len(tumor_seqs)}")

print(f"Healthy sequences: {len(healthy_seqs)}")

# Load top motifs from Milestone 4

motifs_df = pd.read_csv("results/ranked_motifs_deliverable.csv")

top_motifs = motifs_df["motif"].tolist()

# Count motif occurrences in tumor and healthy

results = []

for motif in top_motifs:

    t_count = sum(1 for s in tumor_seqs if motif in s)

    h_count = sum(1 for s in healthy_seqs if motif in s)

    t_freq = t_count / len(tumor_seqs)

    h_freq = h_count / len(healthy_seqs)

    fold = (t_freq / h_freq) if h_freq > 0 else 999

    results.append({"motif": motif, "tumor_count": t_count, "healthy_count": h_count,

                    "tumor_freq": round(t_freq, 6), "healthy_freq": round(h_freq, 6),

                    "fold_enrichment": round(fold, 2)})

df = pd.DataFrame(results).sort_values("fold_enrichment", ascending=False)

df.to_csv("results/milestone5_specificity_raw.csv", index=False)

print(df.head(20).to_string())

