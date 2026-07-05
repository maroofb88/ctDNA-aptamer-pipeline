import RNA
import pandas as pd

aptamers = [
    ("APT004", "GCTGTATA", "GCGCGAATTCGCGCGAATTCGTATACAGCCGAATTCGCGCGAATTCGCGC", 21.0),
    ("APT003", "TAGATACC", "GCGCGAATTCGCGCGAATTCGGGTATCTACGAATTCGCGCGAATTCGCGC", 18.0),
    ("APT006", "CAATCTAC", "GCGCGAATTCGCGCGAATTCGGTAGATTGCGAATTCGCGCGAATTCGCGC", 16.0),
    ("APT010", "TATTAGGG", "GCGCGAATTCGCGCGAATTCGCCCTAATACGAATTCGCGCGAATTCGCGC", 15.0),
    ("APT008", "GTATCATA", "GCGCGAATTCGCGCGAATTCGTATGATACCGAATTCGCGCGAATTCGCGC", 20.0),
    ("APT001", "GGTATTGC", "GCGCGAATTCGCGCGAATTCGGCAATACCCGAATTCGCGCGAATTCGCGC", 17.0),
    ("APT009", "CTAGTACT", "GCGCGAATTCGCGCGAATTCGAGTACTAGCGAATTCGCGCGAATTCGCGC", 16.0),
    ("APT005", "GCCTACAC", "GCGCGAATTCGCGCGAATTCGGTGTAGGCCGAATTCGCGCGAATTCGCGC", 8.5),
    ("APT007", "AAACGTAT", "GCGCGAATTCGCGCGAATTCGATACGTTTCGAATTCGCGCGAATTCGCGC", 13.0),
    ("APT002", "TCAATTGA", "GCGCGAATTCGCGCGAATTCGTCAATTGACGAATTCGCGCGAATTCGCGC", 12.5),
]

results = []
for apt_id, motif, seq, fold_enrich in aptamers:
    fc = RNA.fold_compound(seq)
    mfe_struct, mfe = fc.mfe()
    # Generate suboptimal structures within 5 kcal/mol of MFE
    subopt = fc.subopt(500)  # delta in units of 0.01 kcal/mol = 5 kcal/mol
    n_subopt = len(subopt)
    # Check if probe region is in loop in MFE structure
    probe_struct = mfe_struct[21:29]
    probe_in_loop = probe_struct.count('.') == len(probe_struct)
    # Energy gap to next best structure
    if n_subopt > 1:
        next_energy = subopt[1].energy / 100.0
        energy_gap = round(next_energy - mfe, 2)
    else:
        energy_gap = None

    results.append({
        "aptamer_id": apt_id,
        "motif": motif,
        "fold_enrichment": fold_enrich,
        "mfe": round(mfe, 2),
        "mfe_structure": mfe_struct,
        "probe_in_loop_mfe": probe_in_loop,
        "subopt_within_5kcal": n_subopt,
        "energy_gap_to_next": energy_gap
    })
    print(f"{apt_id} | {motif} | MFE: {round(mfe,2)} | Subopt structures: {n_subopt} | Gap to next: {energy_gap} | Probe in loop: {probe_in_loop}")

df = pd.DataFrame(results)
df.to_csv("results/suboptimal_structures.csv", index=False)
print("\nSaved.")
