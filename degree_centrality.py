
import networkx as nx

G = nx.read_edgelist(
    "ChG-TargetDecagon_targets.csv",
    delimiter=",",
    nodetype=str,
    data=False
)


# Original analysis (WITH CALCIUM)

degree_centrality = nx.degree_centrality(G)

# top drugs
drugs = [n for n in G.nodes() if n.startswith("CID")]
top_drugs = sorted(drugs, key=lambda n: degree_centrality[n], reverse=True)[:10]

print("\nTop 10 drugs:")
print("Drug -- Degree -- Centrality")

for x in top_drugs:
    print(x, G.degree(x), round(degree_centrality[x], 4))

# top genes
genes = [n for n in G.nodes() if n.strip().isdigit()]
top_genes = sorted(genes, key=lambda n: degree_centrality[n], reverse=True)[:10]

print("\nTop 10 genes:")
print("Gene -- Degree -- Centrality")

for x in top_genes:
    print(x.strip(), G.degree(x), round(degree_centrality[x], 4))


# Analysis WITHOUT CALCIUM

G2 = G.copy()
G2.remove_node("CID000000271")

degree_centrality_2 = nx.degree_centrality(G2)

# Top 10 drugs
drugs_2 = [n for n in G2.nodes() if n.startswith("CID")]
top_drugs_2 = sorted(drugs_2, key=lambda n: degree_centrality_2[n], reverse=True)[:10]

print("\nTop 10 drugs (no calcium):")
print("Drug -- Degree -- Centrality")

for x in top_drugs_2:
    print(x, G2.degree(x), round(degree_centrality_2[x], 4))

# Top 10 genes
genes_2 = [n for n in G2.nodes() if n.strip().isdigit()]
top_genes_2 = sorted(genes_2, key=lambda n: degree_centrality_2[n], reverse=True)[:10]

print("\nTop 10 genes (no calcium):")
print("Gene -- Degree -- Centrality")

for x in top_genes_2:
    print(x.strip(), G2.degree(x), round(degree_centrality_2[x], 4))
