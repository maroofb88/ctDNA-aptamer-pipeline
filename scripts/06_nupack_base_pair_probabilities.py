import nupack
import pandas as pd
import json

df = pd.read_csv(r'E:\projects\ctDNA_aptamer_project\results\milestone6_final_aptamers.csv')

results = []
for _, row in df.iterrows():
    seq = row['sequence']
    probe = row['probe']
    model = nupack.Model(material='dna', celsius=37)
    
    # Base pair probabilities
    result = nupack.pfunc(strands=[seq], model=model)
    bpp = nupack.pairs(strands=[seq], model=model)
    
    # Get unpaired probability for each nucleotide in probe region
    probe_start = seq.find(probe)
    probe_end = probe_start + len(probe)
    
    # Unpaired probability = 1 - sum of pairing probabilities
    bpp_matrix = bpp.to_array()
    n = len(seq)
    unpaired_probs = []
    for i in range(probe_start, probe_end):
        paired_prob = sum(bpp_matrix[i][j] for j in range(n) if j != i)
        unpaired_prob = round(1 - paired_prob, 4)
        unpaired_probs.append(unpaired_prob)
    
    avg_unpaired = round(sum(unpaired_probs) / len(unpaired_probs), 4)
    min_unpaired = round(min(unpaired_probs), 4)
    
    print(f"Rank {row['final_rank']} | {row['aptamer_id']} | {row['motif']}")
    print(f"  Probe unpaired probs: {unpaired_probs}")
    print(f"  Avg unpaired prob: {avg_unpaired} | Min: {min_unpaired}")
    print()
    
    results.append({
        'final_rank': row['final_rank'],
        'aptamer_id': row['aptamer_id'],
        'motif': row['motif'],
        'probe': probe,
        'probe_unpaired_probs': str(unpaired_probs),
        'avg_probe_unpaired_prob': avg_unpaired,
        'min_probe_unpaired_prob': min_unpaired,
        'partition_func': round(float(result[0]), 6)
    })

out = pd.DataFrame(results)
out.to_csv(r'E:\projects\ctDNA_aptamer_project\results\nupack_bpp.csv', index=False)
print('Saved.')