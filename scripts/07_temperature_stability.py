import RNA
import pandas as pd

aptamers = [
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

temperatures = [4, 25, 37, 42, 55, 65]
results = []

for apt_id, motif, probe, seq, fold_enrich in aptamers:
    for temp in temperatures:
        md = RNA.md()
        md.temperature = temp
        fc = RNA.fold_compound(seq, md)
        struct, mfe = fc.mfe()
        _, ens_fe = fc.pf()
        # Fraction folded = probability of being in MFE structure
        # Approximated as exp(-(mfe - ens_fe) / RT) where RT ~ 0.593 at 37C
        RT = 0.001987 * (temp + 273.15)
        frac_folded = round(min(1.0, 2.718 ** ((ens_fe - mfe) / RT)), 4)
        results.append({
            "aptamer_id": apt_id,
            "motif": motif,
            "fold_enrichment": fold_enrich,
            "temperature_C": temp,
            "mfe": round(mfe, 2),
            "ensemble_fe": round(ens_fe, 2),
            "ens_diversity": round(mfe - ens_fe, 3),
            "frac_folded": frac_folded
        })
        print(f"{apt_id} | {motif} | {temp}°C | MFE: {round(mfe,2)} | Frac folded: {frac_folded}")

df = pd.DataFrame(results)
df.to_csv("results/temperature_stability.csv", index=False)
print("\nSaved to results/temperature_stability.csv")
