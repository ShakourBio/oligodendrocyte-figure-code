# Figure 3H: ssGSEA of gene-level RPKM matrices (one assay per run).
# Adapted from the Goncalo_Human cells in ssGSEA.ipynb.
import argparse
import os
import pandas as pd
import gseapy as gp
parser = argparse.ArgumentParser(description="Score a Figure 3H gene-by-sample matrix")
parser.add_argument("expression_file", help="Gene-level RPKM CSV")
parser.add_argument("gmt_file", help="Age signature GMT")
parser.add_argument("output_dir", help="Directory for ssGSEA result")
args = parser.parse_args()
expression_file = args.expression_file
gmt_file = args.gmt_file
output_dir = args.output_dir
os.makedirs(output_dir, exist_ok=True)
# -------------------------------
# 3. Read and Prepare Expression Data
# -------------------------------
# Read expression data
expr_df = pd.read_csv(expression_file, sep=',')  # Adjust 'sep' if needed

# Strip whitespace from column names
expr_df.columns = expr_df.columns.str.strip()

# Identify the gene symbol column
possible_gene_symbol_columns = ['Symbol', 'Gene', 'GeneSymbol', 'gene', 'symbol', 'NAME']
found_gene_symbol_column = None
for col in expr_df.columns:
    if col in possible_gene_symbol_columns:
        found_gene_symbol_column = col
        break

if found_gene_symbol_column is None:
    raise KeyError("Could not find a column for gene symbols. Please check the column names in your data.")

# Set the gene symbol as the index
expr_df.set_index(found_gene_symbol_column, inplace=True)

# Convert all expression values to numeric, coerce errors to NaN
expr_df = expr_df.apply(pd.to_numeric, errors='coerce')

# Remove duplicates by averaging their values
expr_df = expr_df.groupby(expr_df.index).mean()

# -------------------------------
# 4. Perform ssGSEA
# -------------------------------
ss = gp.ssgsea(
    data=expr_df,
    gene_sets=gmt_file,
    outdir=None,  # No output files from gseapy directly
    sample_norm_method='rank',
    permutation_num=0,    # No permutations for ssGSEA
    no_plot=True,
    threads=4,
    min_size=15,
    max_size=15000
)

# Save the GSEApy result table, including Name, Term, ES and NES.
# Keep the existing output filename for compatibility.
result = ss.res2d.copy()
output_file = os.path.join(output_dir, 'Ssgsea_enrichment_scores_ES.csv')
result.to_csv(output_file)
print(f"ssGSEA result table saved at: {output_file}")

