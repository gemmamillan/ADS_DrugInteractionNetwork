import sys
import numpy as np
import random
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

csv = sys.argv[1] if len(sys.argv) > 1 else "ChG-TargetDecagon_targets.csv"
calcium = "CID000000271"
red, blue, gold = "tab:red", "tab:blue", "gold"

#read the graph (strip because of windows line endings)
with open(csv) as f:
    lines = [l.strip() for l in f if l.strip() and not l.startswith("#")]
G = nx.parse_edgelist(lines, delimiter=",", nodetype=str, data=False)
is_drug = lambda n: n.startswith("CID") #checking whether it's a drug with its prefix
short = lambda n: n.replace("CID", "").lstrip("0")
comps = sorted(nx.connected_components(G), key=len, reverse=True) #connected components are found by BFS traversal for later plot

#calcium is linked to 78% of the genes and hides the structure, so it is removed from figures 1, 3 and 5 
#(degree distribution keeps it bc in a histogram it's easier to see its effect without the visualisation being less clear)
G2 = G.copy()
G2.remove_node(calcium)

#figure 1: overall network (largest component without calcium)
lcc = G2.subgraph(max(nx.connected_components(G2), key=len))
pos = nx.spring_layout(lcc, seed=42, iterations=60)
hubs = sorted([n for n in lcc if is_drug(n)], key=lcc.degree, reverse=True)[:10] #top 10 nodes by degree are highlighted (most important ones)
plt.figure(figsize=(10, 8))
nx.draw_networkx_edges(lcc, pos, alpha=0.05, width=0.3)
nx.draw_networkx_nodes(lcc, pos, node_size=4, alpha=0.6,
                       node_color=[red if is_drug(n) else blue for n in lcc])
nx.draw_networkx_nodes(lcc, pos, nodelist=hubs, node_size=90, node_color=gold, edgecolors="black")
nx.draw_networkx_labels(lcc, pos, labels={n: short(n) for n in hubs[:5]}, font_size=7, verticalalignment="bottom")
plt.title("drug-target network without Ca2+ (red = drugs, blue = genes, yellow = top 10 drugs by degree)")
plt.axis("off")
plt.tight_layout()
plt.savefig("fig1_network.png", dpi=200)
plt.close()

#figure 2: degree distribution of drugs and genes (log-log)
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
for ax, test, c, lab in ((axes[0], is_drug, red, "drugs"), (axes[1], lambda n: not is_drug(n), blue, "genes")):
    d = [G.degree(n) for n in G if test(n)]
    ax.hist(d, bins=np.logspace(0, np.log10(max(d)) + 0.05, 30), color=c, alpha=0.8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("degree")
    ax.set_ylabel("number of nodes")
    ax.set_title(f"degree distribution of {lab} (n = {len(d)})")
plt.tight_layout()
plt.savefig("fig2_degree_distribution.png", dpi=200)
plt.close()

#figure 3: subnetwork of the top 20 drugs and top 20 genes by betweenness (without calcium)
bc = nx.betweenness_centrality(G2, normalized=True)
top_d = sorted([n for n in G2 if is_drug(n)], key=bc.get, reverse=True)[:20]
top_g = sorted([n for n in G2 if not is_drug(n)], key=bc.get, reverse=True)[:20] #same filtering as in the first figure
H = G2.subgraph(top_d + top_g)
H = H.subgraph(max(nx.connected_components(H), key=len)) #plot the connected components
pos3 = nx.spring_layout(H, seed=42, k=0.4)
plt.figure(figsize=(9, 7))
nx.draw_networkx_edges(H, pos3, alpha=0.3)
nx.draw_networkx_nodes(H, pos3, node_size=[300 + 40000 * bc[n] for n in H],
                       node_color=[red if is_drug(n) else blue for n in H], alpha=0.85)
nx.draw_networkx_labels(H, pos3, labels={n: short(n) for n in H}, font_size=6)
plt.title("top betweenness nodes (red = drugs, blue = genes, size = betweenness)")
plt.axis("off")
plt.tight_layout()
plt.savefig("fig3_subnetwork.png", dpi=200)
plt.close()

#figure 4: size of each connected component (log scale because of the giant one)
plt.figure(figsize=(7, 4.5))
sizes = [len(c) for c in comps]
bars = plt.bar(range(1, len(sizes) + 1), sizes, color=["grey"] + ["tab:orange"] * (len(sizes) - 1)) #one bar per component, highlighting the greatest one
plt.bar_label(bars, fontsize=8)
plt.yscale("log") #we need to sacle it logarithmically because if not, the small components would not be visible
plt.xticks(range(1, len(sizes) + 1))
plt.xlabel("component")
plt.ylabel("number of nodes")
plt.title("size of the 12 connected components")
plt.tight_layout()
plt.savefig("fig4_component_sizes.png", dpi=200)
plt.close()

#figure 5: longest shortest path from the top betweenness drug, drawn inside the whole network (same layout as figure 1)
source = max([n for n in lcc if is_drug(n)], key=bc.get)
dist = nx.single_source_shortest_path_length(lcc, source)
#taking the drug with the largest distance gives the farthest drug from the top-betweenness drug, longest shortest path is drawn from it
target = max([n for n in lcc if is_drug(n)], key=dist.get)
#with the following lines, we graphically highlight the path 
path = nx.shortest_path(lcc, source, target) 
path_edges = list(zip(path, path[1:]))
plt.figure(figsize=(10, 8))
nx.draw_networkx_edges(lcc, pos, alpha=0.05, width=0.3)
nx.draw_networkx_nodes(lcc, pos, node_size=4, alpha=0.3, node_color="lightgrey") #rest of the network appears more dim in the background
nx.draw_networkx_edges(lcc, pos, edgelist=path_edges, width=2.5, edge_color="black")
nx.draw_networkx_nodes(lcc, pos, nodelist=path, node_size=[60 + 15000 * bc[n] for n in path], edgecolors="black",
                       node_color=[red if is_drug(n) else blue for n in path])
nx.draw_networkx_labels(lcc, pos, labels={n: short(n) for n in path}, font_size=7, verticalalignment="bottom")
plt.title(f"longest shortest path from the top betweenness drug ({len(path_edges)} edges; red = drugs, blue = genes)")
plt.axis("off")
plt.tight_layout()
plt.savefig("fig5_shortest_path.png", dpi=200)
plt.close()

#figure 6: degree vs betweenness, popular targets (HTR2A) are not the same as bridges (KCNH2)
names = {"3356": "HTR2A", "3757": "KCNH2", "1576": "CYP3A4", "55244": "SLC47A1"} #genes discussed in the conclusions
plt.figure(figsize=(7.5, 5.5))
for test, c, lab in ((is_drug, red, "drugs"), (lambda n: not is_drug(n), blue, "genes")):
    nz = [n for n in G2 if test(n) and bc[n] > 0] #betweenness 0 cannot be shown here
    plt.scatter([G2.degree(n) for n in nz], [bc[n] for n in nz], s=10, alpha=0.4, color=c, label=lab)
for g, name in names.items():
    plt.scatter(G2.degree(g), bc[g], s=70, color="gold", edgecolors="black", zorder=3) #important genes are highlighted
    plt.annotate(name, (G2.degree(g), bc[g]), xytext=(6, 4), textcoords="offset points", fontsize=9)
plt.xscale("log")
plt.yscale("log")
plt.xlabel("degree (number of interactions)")
plt.ylabel("betweenness centrality")
plt.title("degree vs betweenness without Ca2+ (nodes with betweenness > 0)")
plt.legend()
plt.tight_layout()
plt.savefig("fig6_degree_vs_betweenness.png", dpi=200)
plt.close()
 
#figure 7: robustness: removing bridges fragments the network faster than removing hubs or random nodes
by_bc = sorted(G2, key=bc.get, reverse=True) #highest betweenness first
by_deg = sorted(G2, key=G2.degree, reverse=True) #highest degree first
random.seed(42)
by_rand = random.sample(list(G2), len(G2)) #random order as a control
 
def lcc_curve(order, steps=50):
    H = G2.copy()
    out = [max(len(c) for c in nx.connected_components(H)) / len(G2)]
    for n in order[:steps]:
        H.remove_node(n) #remove one node, and then measure the largest component again
        out.append(max(len(c) for c in nx.connected_components(H)) / len(G2))
    return out
 
plt.figure(figsize=(7, 4.5))
for order, lab in ((by_bc, "highest betweenness"), (by_deg, "highest degree"), (by_rand, "random")):
    plt.plot(lcc_curve(order), label=lab)
plt.xlabel("nodes removed")
plt.ylabel("largest component (fraction of the network without Ca2+)") #starts below 1 because many genes only bind to Ca
plt.title("robustness of the network to node removal")
plt.legend()
plt.tight_layout()
plt.savefig("fig7_robustness.png", dpi=200)
plt.close()
print("saved 7 figures")