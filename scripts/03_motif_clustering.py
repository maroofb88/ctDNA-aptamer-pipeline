import pandas as pd

def overlap(a, b, min_overlap=4):
    for i in range(min_overlap, min(len(a), len(b))+1):
        if a.endswith(b[:i]):
            return i
    return 0

df = pd.read_csv('results/milestone5_prioritized_final.csv')
motifs = df['motif'].tolist()

clusters = []
used = set()
for i, m in enumerate(motifs):
    if i in used:
        continue
    cluster = [i]
    for j, n in enumerate(motifs):
        if j == i or j in used:
            continue
        if overlap(m, n) >= 4 or overlap(n, m) >= 4 or m in n or n in m:
            cluster.append(j)
            used.add(j)
    used.add(i)
    clusters.append(cluster)

rows = []
for c_id, cluster in enumerate(clusters):
    rep = motifs[cluster[0]]
    members = [motifs[i] for i in cluster]
    avg_fold = df.iloc[cluster]['fold_enrichment'].mean()
    rows.append({'cluster_id': c_id+1, 'consensus_motif': rep,
                 'num_members': len(members), 'avg_fold_enrichment': round(avg_fold,2),
                 'members': ','.join(members)})

clusters_df = pd.DataFrame(rows).sort_values('avg_fold_enrichment', ascending=False).reset_index(drop=True)
clusters_df.to_csv('results/milestone5_clusters.csv', index=False)
print(f'Total clusters: {len(clusters_df)}')
print(clusters_df[['cluster_id','consensus_motif','num_members','avg_fold_enrichment']].to_string())
