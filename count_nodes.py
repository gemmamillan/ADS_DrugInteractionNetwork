drugs = set()
genes = set()

drugs_to_genes = {}
gene_to_drugs = {}


with open('ChG-TargetDecagon_targets.csv', "r") as f:
    next(f)  # Skip the header line (# Drug,Gene)
    for line in f:
        line = line.strip()
        if line:
            drug, gene = line.split(",")
            drugs.add(drug)
            genes.add(gene)

            if drug not in drugs_to_genes:
                drugs_to_genes[drug] = set()
            drugs_to_genes[drug].add(gene)

            if gene not in gene_to_drugs:
                gene_to_drugs[gene] = set()
            gene_to_drugs[gene].add(drug)
            

print(f"Unique Drugs: {len(drugs)}")
print(f"Unique Genes: {len(genes)}")

print()

#1.Calculate degree (number of connections) for each node
genes_per_drug = {drug: len(genes) for drug, genes in drugs_to_genes.items()}
drugs_per_gene = {gene: len(drugs) for gene, drugs in gene_to_drugs.items()}

#2. Print Top 5 Most Connected Drugs & Genes
print("Top 5 Drugs (most genes targeted):")
for drug, count in sorted(genes_per_drug.items(), key=lambda x: x[1], reverse=True)[:5]:
    print(f"  {drug}: {count} genes")

print("\nTop 5 Genes (targeted by most drugs):")
for gene, count in sorted(drugs_per_gene.items(), key=lambda x: x[1], reverse=True)[:5]:
    print(f"  {gene}: {count} drugs")


