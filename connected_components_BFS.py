import networkx as nx

#read our data graph!
G = nx.read_edgelist(
    "ChG-TargetDecagon_targets.csv",
    delimiter=",",
    nodetype=str,
    data=False
)

# Generate a sorted list of connected components, largest first.

print([len(c) for c in sorted(nx.connected_components(G), key=len, reverse=True)])

# If you only want the largest connected component, it’s more efficient to use max instead of sort.
largest_cc = max(nx.connected_components(G), key=len)

# To create the induced subgraph of each component use:
S = [G.subgraph(c).copy() for c in nx.connected_components(G)]