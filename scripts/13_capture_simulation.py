import pandas as pd
from collections import defaultdict

def read_fasta(path):
    seqs = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line.startswith(">") and line:
                seqs.append(line.upper())
    return seqs

# Load sequences
tumor_seqs = read_fasta("results/sequences_tumor_all4_100k.fasta")
healthy_seqs = read_fasta("results/sequences_healthy_100k.fasta")

# Load top 50 motifs
motifs_df = pd.read_csv("results/milestone5_prioritized_final.csv")
motifs = motifs_df["motif"].tolist()

print(f"Tumor sequences: {len(tumor_seqs)}")
print(f"Healthy sequences: {len(healthy_seqs)}")
print(f"Aptamer target motifs: {len(motifs)}")

# Simulate pre-capture conditions
# Assume realistic ctDNA fraction in blood: 1% tumor, 99% healthy
# Total virtual fragments = tumor + healthy pool
tumor_fraction_pre = 0.01  # 1% ctDNA (realistic early cancer)
healthy_fraction_pre = 0.99

print(f"\n--- PRE-CAPTURE ---")
print(f"Assumed tumor ctDNA fraction: {tumor_fraction_pre*100}%")
print(f"Assumed healthy cfDNA fraction: {healthy_fraction_pre*100}%")

# Capture simulation — check each sequence for motif presence
results = []
for top_n in [1, 5, 10, 20, 50]:
    target_motifs = motifs[:top_n]
    
    # Count captured fragments
    tumor_captured = sum(1 for s in tumor_seqs if any(m in s for m in target_motifs))
    healthy_captured = sum(1 for s in healthy_seqs if any(m in s for m in target_motifs))
    
    tumor_not_captured = len(tumor_seqs) - tumor_captured
    healthy_not_captured = len(healthy_seqs) - healthy_captured
    
    # Capture rates
    sensitivity = tumor_captured / len(tumor_seqs)
    specificity = healthy_not_captured / len(healthy_seqs)
    false_positive_rate = healthy_captured / len(healthy_seqs)
    
    # Post-capture enrichment
    # Weight by pre-capture fractions
    tumor_captured_weighted = tumor_captured * tumor_fraction_pre
    healthy_captured_weighted = healthy_captured * healthy_fraction_pre
    
    total_captured = tumor_captured_weighted + healthy_captured_weighted
    tumor_fraction_post = tumor_captured_weighted / total_captured if total_captured > 0 else 0
    
    enrichment_fold = tumor_fraction_post / tumor_fraction_pre if tumor_fraction_pre > 0 else 0
    
    results.append({
        "aptamers_used": top_n,
        "tumor_captured": tumor_captured,
        "healthy_captured": healthy_captured,
        "sensitivity_pct": round(sensitivity * 100, 2),
        "specificity_pct": round(specificity * 100, 2),
        "false_positive_rate_pct": round(false_positive_rate * 100, 2),
        "tumor_fraction_pre_pct": round(tumor_fraction_pre * 100, 2),
        "tumor_fraction_post_pct": round(tumor_fraction_post * 100, 4),
        "enrichment_fold": round(enrichment_fold, 2)
    })
    
    print(f"\n--- Top {top_n} aptamers ---")
    print(f"  Tumor captured: {tumor_captured}/100,000 ({sensitivity*100:.2f}%)")
    print(f"  Healthy captured: {healthy_captured}/100,000 ({false_positive_rate*100:.2f}%)")
    print(f"  Sensitivity: {sensitivity*100:.2f}%")
    print(f"  Specificity: {specificity*100:.2f}%")
    print(f"  Pre-capture tumor fraction: {tumor_fraction_pre*100:.2f}%")
    print(f"  Post-capture tumor fraction: {tumor_fraction_post*100:.4f}%")
    print(f"  Enrichment fold: {enrichment_fold:.2f}x")

df = pd.DataFrame(results)
df.to_csv("results/capture_simulation.csv", index=False)
print("\nSaved to results/capture_simulation.csv")
