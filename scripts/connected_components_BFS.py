import networkx as nx
import pandas as pd

#read our data graph!
G = nx.read_edgelist(
    "ChG-TargetDecagon_targets.csv",
    delimiter=",",
    nodetype=str,
    data=False
)

print('How many nodes we have on each of the connected components?')
# Generate a sorted list of connected components, largest first.
print([len(c) for c in sorted(nx.connected_components(G), key=len, reverse=True)])
#how many nodes we have on each

# If you only want the largest connected component, it’s more efficient to use max instead of sort.
largest_cc = max(nx.connected_components(G), key=len)
print('Largest connected component nodes:', len(largest_cc))

#To add further information to our graph's biological basis we can see the 
#gene or drug molecule content of each connected component.

print('Largest components composition')

#is it a drug molecule?
def is_drug(n): return n.startswith("CID")
#else it's a gene!

rows = []
for i, c in enumerate(sorted(nx.connected_components(G), key=len, reverse=True)):
    S_i = G.subgraph(c)
    n_drugs = sum(is_drug(n) for n in c)
    n_genes = len(c) - n_drugs#if not drug, gene
    rows.append({
        "component": i,
        "nodes": len(c),
        "drugs": n_drugs,
        "genes": n_genes,
        "edges": S_i.number_of_edges(),
        "density": round(nx.density(S_i), 4),
        "diameter": nx.diameter(S_i) if len(c) > 1 else 0,
    })

comp_df = pd.DataFrame(rows)
print(comp_df)

#identify the members of the small components, why are they so isolated?
print('Members of the small components - Connected component length: [2-10]')
for i, c in enumerate(sorted(nx.connected_components(G), key=len, reverse=True)[1:], start=1):
    drugs_c = sorted(n for n in c if is_drug(n))
    genes_c = sorted(n for n in c if not is_drug(n))
    print(f"Component {i}: drugs={drugs_c}, genes={genes_c}")

