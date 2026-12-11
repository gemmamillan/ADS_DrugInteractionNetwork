import random
import networkx as nx
from sklearn.metrics import roc_auc_score
import numpy as np

random.seed(42)

#read in graph
G = nx.read_edgelist(
    "ChG-TargetDecagon_targets.csv",
    delimiter=",",
    nodetype=str,
    data=False
)

# removal of Calcium, as it distorts the hub
G2 = G.copy()
G2.remove_node("CID000000271")

drugs = [n for n in G2.nodes() if n.startswith("CID")]
genes = [n for n in G2.nodes() if n.strip().isdigit()]


# ordering the edges pairwise (drug, gene)
edges = [(u, v) if u.startswith("CID") else (v, u) for u, v in G2.edges()]


def jaccard(a, b):
    A, B = set(H[a]), set(H[b])
    return len(A & B) / len(A | B)

#score: sum over all Jaccard similarities and divide by the number drugs (edges) that affect the gene
def score(d, g):
    sims = [jaccard(d, d2) for d2 in H[g] if d2 != d]
    return sum(sims) / len(sims) if sims else 0


# hiding 10% of edges
H = G2.copy()
test_pos = [] #positive control: there is a link
n_test = int(0.1 * len(edges))
min_deg = 5

for d, g in random.sample(edges, len(edges)): #randomly go through the edges
    if len(test_pos) >= n_test:
        break
    if G2.degree(g) < min_deg:        #we only filter for genes with degree higher than 5 in the original graph
        continue
    if H.degree(d) > 1 and H.degree(g) > 1:   #to not generate isolated nodes
        H.remove_edge(d, g)
        test_pos.append((d, g))


# sampling for negative control
test_neg = [] #negative control: there is no link
cand_genes = [g for g in genes if H.degree(g) >= min_deg] #also here we only icnlude genes with min_deg > 5

while len(test_neg) < len(test_pos):
    d, g = random.choice(drugs), random.choice(cand_genes)
    if not G2.has_edge(d, g):
        test_neg.append((d, g))



# validation with AUC score
y_true = [1] * len(test_pos) + [0] * len(test_neg)
y_score = [score(d, g) for d, g in test_pos + test_neg]
print("AUC:", round(roc_auc_score(y_true, y_score), 3))


#Baseline AUC: based on the degrees
s_base  = [H.degree(g) for d, g in test_pos + test_neg]
print("Baseline AUC (gene degree):", round(roc_auc_score(y_true, s_base), 3))


neg_scores = np.array(y_score[len(test_pos):])
for t in [95, 97.5, 99]:
    thr = np.percentile(neg_scores, t)
    recall = (np.array(y_score[:len(test_pos)]) >= thr).mean()
    print(f"Threshold for {t} %:", round(thr, 3), "| Recall:", round(recall, 3))



# actual predictions (now based on the complete network)
H = G2
def predict(drug, top=1, min_deg=5):
    cands = [g for g in genes if not G2.has_edge(drug, g) and G2.degree(g) >= min_deg]
    return sorted(([g, score(drug, g)] for g in cands),key=lambda x: x[1], reverse=True)[:top]


predictions = []
for drug in drugs:
    for pair in predict(drug):
        triplet = [drug] + pair
        predictions.append(triplet)

predictions_sorted = sorted(predictions, key = lambda x: x[2], reverse = True)

print("Top 10 predictions:")
seen = set() #for each gene just the best scoring prediction
i = 0

while len(seen) < 10:
    gene = int(predictions_sorted[i][1])
    if gene not in seen:
        seen.add(gene)
        drug = predictions_sorted[i][0]
        s = predictions_sorted[i][2]
        print("Drug:", drug, "Gene:", gene, "Score:", s)
    i +=1
