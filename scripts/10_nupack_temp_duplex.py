import nupack
import pandas as pd

pairs = [
    ("APT004","GCTGTATA","TATACAGC",21.0),
    ("APT003","TAGATACC","GGTATCTA",18.0),
    ("APT006","CAATCTAC","GTAGATTG",16.0),
    ("APT010","TATTAGGG","CCCTAATA",15.0),
    ("APT008","GTATCATA","TATGATAC",20.0),
    ("APT001","GGTATTGC","GCAATACC",17.0),
    ("APT009","CTAGTACT","AGTACTAG",16.0),
    ("APT005","GCCTACAC","GTGTAGGC",8.5),
    ("APT007","AAACGTAT","ATACGTTT",13.0),
    ("APT002","TCAATTGA","TCAATTGA",12.5),
]

temperatures = [4, 25, 37, 42, 55, 65]
results = []

for apt_id, motif, probe, fold_enrich in pairs:
    for temp in temperatures:
        model = nupack.Model(material='dna', celsius=temp)
        duplex = nupack.mfe(strands=[probe, motif], model=model)
        duplex_mfe = round(duplex[0].energy, 2)
        probe_result = nupack.mfe(strands=[probe], model=model)
        probe_mfe = round(probe_result[0].energy, 2)
        binding_energy = round(duplex_mfe - probe_mfe, 2)
        results.append({
            "aptamer_id": apt_id,
            "motif": motif,
            "probe": probe,
            "fold_enrichment": fold_enrich,
            "temperature_C": temp,
            "duplex_mfe": duplex_mfe,
            "probe_mfe": probe_mfe,
            "binding_energy": binding_energy
        })
        print(f"{apt_id} | {motif} | {temp}C | Duplex MFE: {duplex_mfe} | Binding: {binding_energy}")

df = pd.DataFrame(results)
df.to_csv(r"E:\projects\ctDNA_aptamer_project\results\nupack_temp_duplex.csv", index=False)
print("Saved.")