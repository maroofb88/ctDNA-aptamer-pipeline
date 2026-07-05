import nupack
import pandas as pd

df = pd.read_csv(r'E:\projects\ctDNA_aptamer_project\results\milestone6_final_aptamers.csv')

results = []
for _, row in df.iterrows():
    probe = row['probe']
    motif = row['motif']
    model = nupack.Model(material='dna', celsius=37)
    
    # Calculate duplex MFE between probe and target motif
    duplex_result = nupack.mfe(strands=[probe, motif], model=model)
    duplex_mfe = round(duplex_result[0].energy, 2)
    duplex_struct = str(duplex_result[0].structure)
    
    # Calculate free aptamer MFE (probe alone)
    probe_result = nupack.mfe(strands=[probe], model=model)
    probe_mfe = round(probe_result[0].energy, 2)
    
    # Binding energy = duplex MFE - probe MFE
    binding_energy = round(duplex_mfe - probe_mfe, 2)
    
    print(f"Rank {row['final_rank']} | {row['aptamer_id']} | Motif: {motif} | Probe: {probe}")
    print(f"  Duplex MFE: {duplex_mfe} | Probe MFE: {probe_mfe} | Binding Energy: {binding_energy}")
    print(f"  Duplex structure: {duplex_struct}")
    print()
    
    results.append({
        'final_rank': row['final_rank'],
        'aptamer_id': row['aptamer_id'],
        'motif': motif,
        'probe': probe,
        'duplex_mfe': duplex_mfe,
        'probe_mfe': probe_mfe,
        'binding_energy': binding_energy,
        'duplex_structure': duplex_struct
    })

out = pd.DataFrame(results)
out.to_csv(r'E:\projects\ctDNA_aptamer_project\results\nupack_binding.csv', index=False)
print('Saved.')