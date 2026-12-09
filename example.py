import networkx as nx
from networkx.algorithms import bipartite, community

G = nx.read_edgelist(
    "ChG-TargetDecagon_targets.csv",
    delimiter=",",#we changed the separation of the columns according to our database file
    #in our case, the columns are separated by a comma
    nodetype=str,
    data=False
)


print("Graph statistics")
print("----------------")
print(f"Number of nodes: {G.number_of_nodes()}")
print(f"Number of edges: {G.number_of_edges()}")

print(f"Density: {nx.density(G):.6f}")

#added -> weight
if nx.is_weighted(G):
    print(f"Weighted graph: Yes")
else: 
    print(f'Weighted graph: No')
        

if nx.is_directed(G):
    print(f"Directed graph: Yes")
    print(f"Weakly connected components: {nx.number_weakly_connected_components(G)}")
    print(f"Strongly connected components: {nx.number_strongly_connected_components(G)}")
else:
    print(f"Directed graph: No")
    print(f"Connected components: {nx.number_connected_components(G)}")

degrees = [d for _, d in G.degree()]

print(f"Average degree: {sum(degrees)/len(degrees):.2f}")
print(f"Maximum degree: {max(degrees)}")
print(f"Minimum degree: {min(degrees)}")


#Graph Diameter
#Extract the Largest Connected Component (LCC)
# Diameter and shortest-path length fail on disconnected graphs
largest_cc_nodes = max(nx.connected_components(G), key=len)
G_lcc = G.subgraph(largest_cc_nodes).copy()

print(f"Nodes in Largest Component: {G_lcc.number_of_nodes()} / {G.number_of_nodes()}")

#added
lcc_percentage = (G_lcc.number_of_nodes() / G.number_of_nodes()) * 100
print(f"Percentage in Largest Component: {lcc_percentage:.2f}%")
#

# --- Metric 1 & 2: Diameter and Average Shortest-Path Length ---
# Warning: On graphs with >10,000 nodes, these two lines can take a few minutes
diameter = nx.diameter(G_lcc)
avg_path_length = nx.average_shortest_path_length(G_lcc)

print(f"Diameter (LCC): {diameter}")
print(f"Average Shortest-Path Length (LCC): {avg_path_length:.4f}")


#Clustering coefficient
# --- Metric 3: Bipartite Clustering Coefficient ---
# Standard nx.average_clustering(G) is ALWAYS 0 in bipartite graphs (no triangles exist)
bipartite_clustering = bipartite.average_clustering(G)
print(f"Bipartite Clustering Coefficient: {bipartite_clustering:.4f}")

# --- Metric 4: Community Structure (Louvain) ---
communities = community.louvain_communities(G, seed=42)
modularity = community.modularity(G, communities)

print(f"Number of Communities: {len(communities)}")
print(f"Modularity Score: {modularity:.4f}")