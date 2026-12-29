# Usage: python Figure2_DE_Velmeshev_matrix_to_values.py --matrix MATRIX.h5ad --gmt AGE.gmt --out OUTPUT_DIR
# Matrix obs must include Age, Cell_Type, Individual and Sample; var names are genes.
# Outputs: per-cell ActSum, donor means and gene coverage CSVs. See README.
# Figure 2D/E: Velmeshev normalized gene-activity matrix to signature values
# Source: New_Velmesh.ipynb cells [6] (selection) and [4] (ActSum).
# Input X is already natural-log1p(CP10k) gene activity; this script does not
# generate or normalize the matrix, reconstruct UMAP, or reproduce statistics.
from pathlib import Path
import argparse
import csv
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

parser = argparse.ArgumentParser(description="Figure 2D/E age-signature ActSum")
parser.add_argument("--matrix", type=Path, required=True, help="Full normalized Velmeshev H5AD")
parser.add_argument("--gmt", type=Path, required=True, help="Age_Signatures.gmt")
parser.add_argument("--out", type=Path, required=True, help="New output directory")
args = parser.parse_args()
OUTPUT = args.out
OUTPUT.mkdir(parents=True, exist_ok=True)
outputs = ["velmeshev_age_cell_actsum.csv", "velmeshev_age_donor_actsum.csv", "velmeshev_age_gene_coverage.csv"]
if any((OUTPUT / name).exists() for name in outputs):
    raise FileExistsError("Output already exists; choose a new directory")

# Selected OL/OPC cells with stored log1p(CP10k) gene activity.
# Select the seven ages and OL/OPC cells from the full matrix; keep all genes.
ped = ["758d", "4yr", "6.5yr", "8 yr", "10yr"]
adult = ["25yr", "40yr"]
source = ad.read_h5ad(args.matrix, backed="r")
age = source.obs["Age"].astype(str)
cell_type = source.obs["Cell_Type"].astype(str)
mask = age.isin(ped + adult) & cell_type.isin(["Oligos", "OPC"])
adata = source[np.flatnonzero(mask.to_numpy()), :].to_memory()
source.file.close()
adata.obs = adata.obs.copy()
adata.obs["Age_group"] = np.where(adata.obs["Age"].astype(str).isin(ped), "Pediatric", "Adult")
adata.obs["Lineage"] = adata.obs["Cell_Type"].astype(str).map({"Oligos": "OL", "OPC": "OPC"})
assert set(adata.obs["Age"].astype(str)) == set(ped + adult), "Missing selected ages"
assert adata.obs_names.is_unique and adata.var_names.is_unique, "Nonunique IDs"

rows = list(csv.reader(args.gmt.read_text(encoding="utf-8-sig").splitlines(), delimiter="\t"))
age_rows = [row for row in rows if row and row[0] == "Age_Signature"]
assert len(age_rows) == 1, "Expected one Age_Signature in the GMT"
genes = list(dict.fromkeys(g.strip().upper() for g in age_rows[0][2:] if g.strip()))

# Match case-insensitively in GMT order; reject ambiguous names.
names = [str(g).upper() for g in adata.var_names]
assert len(names) == len(set(names)), "Ambiguous H5AD gene names"
gene_map = dict(zip(names, adata.var_names))
present = [g for g in genes if g in gene_map]
assert present, "No signature genes found in the H5AD"

# Sum stored activity across signature genes in each cell (ActSum).
matrix = adata[:, [gene_map[g] for g in present]].X
dense = matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)
values = dense.astype(np.float32).astype(np.float64)
scores = values.sum(axis=1, dtype=np.float64)
assert np.isfinite(scores).all(), "Non-finite scores"

# Average cells within each donor and lineage, as in the revision.
fields = ["Individual", "Sample", "Age", "Age_group", "Lineage"]
cells = adata.obs[fields].copy()
cells.insert(0, "Cell", cells.index.astype(str))
cells[fields] = cells[fields].astype(str)
cells["ActSum"] = scores
donors = cells.groupby(fields, observed=True)["ActSum"].agg(["mean", "size"]).reset_index()
donors = donors.rename(columns={"mean": "Donor_mean", "size": "N_cells"})
coverage = pd.DataFrame({"Gene": genes, "Present": [g in gene_map for g in genes]})
cells.to_csv(OUTPUT / "velmeshev_age_cell_actsum.csv", index=False)
donors.to_csv(OUTPUT / "velmeshev_age_donor_actsum.csv", index=False)
coverage.to_csv(OUTPUT / "velmeshev_age_gene_coverage.csv", index=False)
print(f"Age signature: {len(present)} of {len(genes)} genes present")
