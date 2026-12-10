import sys
import random
import networkx as nx
from scipy.stats import spearmanr

csv = sys.argv[1] if len(sys.argv) > 1 else "ChG-TargetDecagon_targets.csv"
calcium = "CID000000271"

#read the file (strip because of windows line endings)
with open(csv) as f:
    lines = [l.strip() for l in f if l.strip() and not l.startswith("#")]
G = nx.parse_edgelist(lines, delimiter=",", nodetype=str, data=False)
print("nodes:", G.number_of_nodes(), "edges:", G.number_of_edges())

#betweenness centrality (brandes, exact, normalized between 0 and 1)
bc = nx.betweenness_centrality(G, normalized=True)
print("calcium betweenness:", round(bc[calcium], 4))

#same analysis without calcium, since it is a hub that distorts the paths
G2 = G.copy()
G2.remove_node(calcium)
bc2 = nx.betweenness_centrality(G2, normalized=True)

#helper to print the top n nodes of one type
def top(bc, graph, is_drug, n=10):
    nodes = [x for x in bc if x.startswith("CID") == is_drug]
    nodes.sort(key=lambda x: bc[x], reverse=True)
    print("node -- betweenness -- degree")
    for x in nodes[:n]:
        print(x, round(bc[x], 4), graph.degree(x))

print("\ntop 10 drugs (with calcium)")
top(bc, G, True)
print("\ntop 10 genes (with calcium)")
top(bc, G, False)
print("\ntop 10 drugs (without calcium)")
top(bc2, G2, True)
print("\ntop 10 genes (without calcium)")
top(bc2, G2, False)

#is betweenness just degree? spearman correlation
nodes = list(G2.nodes())
rho, _ = spearmanr([G2.degree(x) for x in nodes], [bc2[x] for x in nodes])
print("\nspearman degree vs betweenness (no calcium):", round(rho, 3))

#how many nodes are never between two others
zeros = sum(1 for v in bc2.values() if v == 0) / len(bc2)
print("nodes with betweenness 0:", round(100 * zeros, 1), "%")

#articulation points = nodes whose removal disconnects the graph
art = set(nx.articulation_points(G2))
best = sorted(bc2, key=bc2.get, reverse=True)[:20]
print("articulation points:", len(art), "| in top 20 betweenness:", sum(x in art for x in best))

#robustness: remove 50 nodes and see how big the largest component stays
def lcc_after_removing(order, k=50):
    H = G2.copy()
    H.remove_nodes_from(order[:k])
    return max(len(c) for c in nx.connected_components(H)) / G2.number_of_nodes()

by_deg = sorted(G2.nodes(), key=G2.degree, reverse=True)
random.seed(42)
rand = random.sample(list(G2.nodes()), len(G2))
print("\nlargest component after removing 50 nodes")
print("top betweenness:", round(lcc_after_removing(sorted(bc2, key=bc2.get, reverse=True)), 3))
print("top degree:", round(lcc_after_removing(by_deg), 3))
print("random:", round(lcc_after_removing(rand), 3))
