import RNA
import pandas as pd

def rev_comp(seq):
    comp = {'A':'T','T':'A','G':'C','C':'G'}
    return ''.join(comp[b] for b in reversed(seq.upper()))

def gc_content(seq):
    return round((seq.upper().count('G') + seq.upper().count('C')) / len(seq) * 100, 1)

FLANK = 'GCGCGAATTCGCGCGAATTCGCGC'

def design_aptamers(probe):
    results = []
    for target in [30, 40, 50]:
        flank_len = (target - len(probe)) // 2
        left = FLANK[:flank_len]
        right = rev_comp(left)
        seq = left + probe + right
        fc = RNA.fold_compound(seq)
        struct, mfe = fc.mfe()
        _, ens_fe = fc.pf()
        probe_start = seq.find(probe)
        probe_struct = struct[probe_start:probe_start+len(probe)]
        fc2 = RNA.fold_compound(probe)
        _, probe_mfe = fc2.mfe()
        results.append({
            "scaffold": f"{target}nt",
            "sequence": seq,
            "length": len(seq),
            "structure": struct,
            "mfe": round(mfe, 2),
            "ensemble_fe": round(ens_fe, 2),
            "ens_diversity": round(mfe - ens_fe, 3),
            "gc_content_pct": gc_content(seq),
            "probe_gc_pct": gc_content(probe),
            "probe_self_mfe": round(probe_mfe, 2),
            "probe_accessible": "YES" if probe_struct.count('.') >= len(probe)//2 else "NO"
        })
    return results

df = pd.read_csv("results/milestone5_prioritized_final.csv")
all_aptamers = []
for _, row in df.iterrows():
    motif = row["motif"]
    probe = rev_comp(motif)
    for apt in design_aptamers(probe):
        apt["motif_rank"] = int(row["rank"])
        apt["motif"] = motif
        apt["probe"] = probe
        apt["fold_enrichment"] = row["fold_enrichment"]
        all_aptamers.append(apt)

result = pd.DataFrame(all_aptamers)
result["score"] = round((result["mfe"]*0.5) + (result["ens_diversity"]*10) - (result["fold_enrichment"]*0.3), 3)
result = result.sort_values("score").reset_index(drop=True)
result["aptamer_id"] = ["APT" + str(i+1).zfill(3) for i in range(len(result))]
result.to_csv("results/aptamer_all_final.csv", index=False)
print(f"Total aptamers: {len(result)}")
print(result[["aptamer_id","motif","scaffold","length","mfe","gc_content_pct","probe_accessible","fold_enrichment","score"]].head(15).to_string())
