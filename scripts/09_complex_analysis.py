import RNA
import pandas as pd

pairs = [
    ("APT004", "GCTGTATA", "TATACAGC", "GCGCGAATTCGCGCGAATTCGTATACAGCCGAATTCGCGCGAATTCGCGC", 21.0),
    ("APT003", "TAGATACC", "GGTATCTA", "GCGCGAATTCGCGCGAATTCGGGTATCTACGAATTCGCGCGAATTCGCGC", 18.0),
    ("APT006", "CAATCTAC", "GTAGATTG", "GCGCGAATTCGCGCGAATTCGGTAGATTGCGAATTCGCGCGAATTCGCGC", 16.0),
    ("APT010", "TATTAGGG", "CCCTAATA", "GCGCGAATTCGCGCGAATTCGCCCTAATACGAATTCGCGCGAATTCGCGC", 15.0),
    ("APT008", "GTATCATA", "TATGATAC", "GCGCGAATTCGCGCGAATTCGTATGATACCGAATTCGCGCGAATTCGCGC", 20.0),
    ("APT001", "GGTATTGC", "GCAATACC", "GCGCGAATTCGCGCGAATTCGGCAATACCCGAATTCGCGCGAATTCGCGC", 17.0),
    ("APT009", "CTAGTACT", "AGTACTAG", "GCGCGAATTCGCGCGAATTCGAGTACTAGCGAATTCGCGCGAATTCGCGC", 16.0),
    ("APT005", "GCCTACAC", "GTGTAGGC", "GCGCGAATTCGCGCGAATTCGGTGTAGGCCGAATTCGCGCGAATTCGCGC", 8.5),
    ("APT007", "AAACGTAT", "ATACGTTT", "GCGCGAATTCGCGCGAATTCGATACGTTTCGAATTCGCGCGAATTCGCGC", 13.0),
    ("APT002", "TCAATTGA", "TCAATTGA", "GCGCGAATTCGCGCGAATTCGTCAATTGACGAATTCGCGCGAATTCGCGC", 12.5),
]

results = []
for apt_id, motif, probe, seq, fold_enrich in pairs:
    # Cofold: aptamer full sequence & target motif together
    cofold_seq = seq + "&" + motif
    fc = RNA.fold_compound(cofold_seq)
    struct, mfe = fc.mfe()
    
    # Also fold aptamer alone and motif alone
    fc_apt = RNA.fold_compound(seq)
    _, mfe_apt = fc_apt.mfe()
    
    fc_motif = RNA.fold_compound(motif)
    _, mfe_motif = fc_motif.mfe()
    
    # Interaction energy = complex MFE - (aptamer MFE + motif MFE)
    interaction_energy = round(mfe - (mfe_apt + mfe_motif), 2)
    
    # Count base pairs in complex
    paired_in_complex = struct.count('(') + struct.count(')')
    
    results.append({
        "aptamer_id": apt_id,
        "motif": motif,
        "probe": probe,
        "fold_enrichment": fold_enrich,
        "complex_mfe": round(mfe, 2),
        "aptamer_mfe": round(mfe_apt, 2),
        "motif_mfe": round(mfe_motif, 2),
        "interaction_energy": interaction_energy,
        "complex_structure": struct,
        "total_base_pairs": paired_in_complex // 2
    })
    print(f"{apt_id} | {motif} | Complex MFE: {round(mfe,2)} | Interaction: {interaction_energy} | Structure: {struct}")

df = pd.DataFrame(results)
df.to_csv("results/complex_analysis.csv", index=False)
print("\nSaved.")
