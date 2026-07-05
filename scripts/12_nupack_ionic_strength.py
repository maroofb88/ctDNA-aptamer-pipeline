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

results = []
for apt_id, motif, probe, fold_enrich in pairs:
    # Default ionic conditions
    model_default = nupack.Model(material='dna', celsius=37)
    # Physiological ionic conditions (150mM NaCl)
    model_physio = nupack.Model(material='dna', celsius=37, sodium=0.15)

    for label, model in [("default", model_default), ("150mM_NaCl", model_physio)]:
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
            "ionic_condition": label,
            "duplex_mfe": duplex_mfe,
            "probe_mfe": probe_mfe,
            "binding_energy": binding_energy
        })
        print(f"{apt_id} | {motif} | {label} | Binding: {binding_energy}")

df = pd.DataFrame(results)
df.to_csv(r"E:\projects\ctDNA_aptamer_project\results\nupack_ionic.csv", index=False)
print("Saved.")