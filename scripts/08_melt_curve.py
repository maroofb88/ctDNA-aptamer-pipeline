import RNA
import pandas as pd

aptamers = [
    ("APT004","GCTGTATA","GCGCGAATTCGCGCGAATTCGTATACAGCCGAATTCGCGCGAATTCGCGC",21.0),
    ("APT003","TAGATACC","GCGCGAATTCGCGCGAATTCGGGTATCTACGAATTCGCGCGAATTCGCGC",18.0),
    ("APT006","CAATCTAC","GCGCGAATTCGCGCGAATTCGGTAGATTGCGAATTCGCGCGAATTCGCGC",16.0),
    ("APT010","TATTAGGG","GCGCGAATTCGCGCGAATTCGCCCTAATACGAATTCGCGCGAATTCGCGC",15.0),
    ("APT008","GTATCATA","GCGCGAATTCGCGCGAATTCGTATGATACCGAATTCGCGCGAATTCGCGC",20.0),
    ("APT001","GGTATTGC","GCGCGAATTCGCGCGAATTCGGCAATACCCGAATTCGCGCGAATTCGCGC",17.0),
    ("APT009","CTAGTACT","GCGCGAATTCGCGCGAATTCGAGTACTAGCGAATTCGCGCGAATTCGCGC",16.0),
    ("APT005","GCCTACAC","GCGCGAATTCGCGCGAATTCGGTGTAGGCCGAATTCGCGCGAATTCGCGC",8.5),
    ("APT007","AAACGTAT","GCGCGAATTCGCGCGAATTCGATACGTTTCGAATTCGCGCGAATTCGCGC",13.0),
    ("APT002","TCAATTGA","GCGCGAATTCGCGCGAATTCGTCAATTGACGAATTCGCGCGAATTCGCGC",12.5),
]

results = []
for apt_id, motif, seq, fold_enrich in aptamers:
    for temp in range(4, 101):
        md = RNA.md()
        md.temperature = temp
        fc = RNA.fold_compound(seq, md)
        _, mfe = fc.mfe()
        _, ens_fe = fc.pf()
        RT = 0.001987 * (temp + 273.15)
        frac_folded = round(min(1.0, 2.718 ** ((ens_fe - mfe) / RT)), 4)
        results.append({
            "aptamer_id": apt_id,
            "motif": motif,
            "temperature_C": temp,
            "mfe": round(mfe, 2),
            "frac_folded": frac_folded
        })

df = pd.DataFrame(results)
df.to_csv("results/melt_curve.csv", index=False)
print(f"Saved {len(df)} data points.")
print("\nSample — APT004 at key temperatures:")
print(df[(df['aptamer_id']=='APT004') & (df['temperature_C'].isin([4,25,37,42,55,65,70,80,90,100]))][['temperature_C','mfe','frac_folded']].to_string())
