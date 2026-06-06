import pandas as pd
import numpy as np
import gseapy as gp
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
import os

print("=== STEP 5: GSEA PATHWAY ENRICHMENT ===")
print("""
WHAT ARE WE DOING?
We have 8,464 upregulated and 6,158 downregulated genes.
But what are these genes DOING together?
Genes work in teams called pathways.
GSEA finds which teams (pathways) are most active or inactive in cancer.

Think of it like this:
- You have a list of 500 broken things in a house
- GSEA groups them: 200 are electrical, 150 are plumbing, 50 are structural
- Now you know the ELECTRICAL SYSTEM is most broken
- In cancer terms: "the cell cycle pathway is most dysregulated"
""")

# ── Load DESeq2 results ───────────────────────────────────────
data_dir = "/home/anshul/Project/tcga-ovarian-rnaseq/data"
fig_dir  = "/home/anshul/Project/tcga-ovarian-rnaseq/figures"
os.makedirs(fig_dir, exist_ok=True)

res_df = pd.read_csv(f"{data_dir}/DESeq2_results.csv")
print(f"Loaded DESeq2 results: {len(res_df)} genes")

# ── Prepare ranked gene list ──────────────────────────────────
# GSEA needs genes ranked by how much they changed
# We use: sign(log2FC) * -log10(pvalue)
# This ranks genes from most downregulated to most upregulated
# Genes with big fold change AND small p-value rank highest

res_clean = res_df.dropna(subset=['log2FoldChange', 'pvalue', 'gene_name'])
res_clean = res_clean[res_clean['gene_name'] != '']

# Calculate ranking score
res_clean['rank_score'] = (
    np.sign(res_clean['log2FoldChange']) *
    -np.log10(res_clean['pvalue'] + 1e-300)
)

# Sort by rank score
res_ranked = res_clean.sort_values('rank_score', ascending=False)
res_ranked = res_ranked.drop_duplicates(subset='gene_name')

# Create ranked series for GSEA
ranked_genes = res_ranked.set_index('gene_name')['rank_score']

print(f"Ranked genes: {len(ranked_genes)}")
print(f"Top 5 upregulated: {list(ranked_genes.head().index)}")
print(f"Top 5 downregulated: {list(ranked_genes.tail().index)}")

# ── Run GSEA ──────────────────────────────────────────────────
# Gene sets from MSigDB Hallmark collection
# 50 carefully curated biological pathways
# Examples: Cell cycle, DNA repair, Apoptosis, Immune response
print("\nRunning GSEA on Hallmark gene sets...")
print("This uses MSigDB Hallmark — 50 key cancer-relevant pathways")

gsea_results = gp.prerank(
    rnk            = ranked_genes,
    gene_sets      = 'MSigDB_Hallmark_2020',
    outdir         = f"{data_dir}/gsea_output",
    min_size       = 15,
    max_size       = 500,
    permutation_num= 1000,
    seed           = 42,
    verbose        = False
)

# Get results
gsea_df = gsea_results.res2d
gsea_df = gsea_df.sort_values('NES', ascending=False)

print(f"\nGSEA complete! Significant pathways (FDR<0.25): "
      f"{sum(gsea_df['FDR q-val'] < 0.25)}")

# Save results
gsea_df.to_csv(f"{data_dir}/gsea_results.csv", index=False)
print("GSEA results saved!")

# ── Plot top pathways ─────────────────────────────────────────
print("\nPlotting top enriched pathways...")

# Filter significant
sig = gsea_df[gsea_df['FDR q-val'] < 0.25].copy()
sig['Term'] = sig['Term'].str.replace('HALLMARK_', '').str.replace('_', ' ')

# Top 10 up and top 10 down
top_up   = sig[sig['NES'] > 0].head(10)
top_down = sig[sig['NES'] < 0].tail(10)
plot_df  = pd.concat([top_up, top_down])
plot_df  = plot_df.sort_values('NES')

# Colours
colors = ['#377EB8' if x < 0 else '#E41A1C' for x in plot_df['NES']]

fig, ax = plt.subplots(figsize=(12, 8))
bars = ax.barh(plot_df['Term'], plot_df['NES'], color=colors)
ax.axvline(x=0, color='black', linewidth=0.8)
ax.set_xlabel('Normalized Enrichment Score (NES)', fontsize=12)
ax.set_title(
    'GSEA Hallmark Pathway Enrichment\nOvarian Cancer vs Normal Ovary',
    fontsize=14, fontweight='bold'
)
ax.set_ylabel('Pathway', fontsize=12)

# Add FDR labels
for i, (idx, row) in enumerate(plot_df.iterrows()):
    fdr = row['FDR q-val']
    label = f"FDR={fdr:.3f}"
    xpos = row['NES'] + (0.05 if row['NES'] > 0 else -0.05)
    ha = 'left' if row['NES'] > 0 else 'right'
    ax.text(xpos, i, label, va='center', ha=ha, fontsize=7, color='grey')

plt.tight_layout()
plt.savefig(f"{fig_dir}/gsea_pathways.png", dpi=300, bbox_inches='tight')
print(f"GSEA plot saved to figures/gsea_pathways.png")

# ── Print top results ─────────────────────────────────────────
print("\n=== TOP ENRICHED PATHWAYS IN TUMOR ===")
print(top_up[['Term', 'NES', 'FDR q-val']].to_string(index=False))

print("\n=== TOP DEPLETED PATHWAYS IN TUMOR ===")
print(top_down[['Term', 'NES', 'FDR q-val']].to_string(index=False))

print("\n=== GSEA COMPLETE ===")
