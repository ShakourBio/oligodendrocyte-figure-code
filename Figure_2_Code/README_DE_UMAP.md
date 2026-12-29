# Figure 2 D/E UMAP and age comparisons

This is a scoped companion to the matrix-to-values script. The revision notebook is a source.  The original notebook and data were not modified.

## Files and provenance

- `Figure2_DE_Velmeshev_umap_statistics.py` is an adapted runnable wrapper. It includes the revision's donor/cell-test helpers from `New_Velmesh.ipynb` execution cell [4] and optional selected-cell UMAP helper from cell [6]. The preview plotting and input validation are new wrapper code.
- `Reference_New_Velmesh_cell6.txt` and `Reference_New_Velmesh_cell4.txt` are copies of the complete corresponding notebook cell sources (indices 4 and 13). They are reference material, not standalone scripts; they retain original local paths and other pipeline stages. Review them before sharing. The notebook itself is unchanged.

## Inputs and usage

First run `Figure2_DE_Velmeshev_matrix_to_values.py` as described in README.md. Supply its cell and donor ActSum CSVs, the combined all-age `Velmeshev_geneActivity_OPC_Oligos_logCP10K_PCA_UMAP.h5ad` reference, and a new output directory:

    python Figure2_DE_Velmeshev_umap_statistics.py CELL.csv DONOR.csv REFERENCE.h5ad NEW_OUTPUT

The H5AD must contain unique cell IDs, `X_umap` and, for the optional secondary UMAP, `X_pca`. Add `--secondary` to the command to recompute the selected-cell UMAP. Input matrices and reference H5AD are not bundled. The output directory must not already exist.

## Outputs and interpretation

`DE_umap_cells.csv` contains the input cell scores and reference coordinates transferred by cell ID, plus optional secondary coordinates. The original all-age UMAP is not reconstructed. The optional embedding uses 30 reference PCs, 50 neighbors, min_dist 0.55 and seed 42; it is a separate selected-cell geometry, sensitive to cell order and software versions. `DE_reference_umap_preview.pdf` is a simple shared-scale preview.

`DE_age_statistics_unadjusted.csv` reports pediatric versus adult within OL and OPC. The primary exact donor-label test uses two adult and five pediatric donor means (21 allocations); Welch is a sensitivity test. Cell-level Mann-Whitney results are descriptive, since cells are nested within donors. The wrapper accepts only Age_Signature and deliberately reports no FDR: the revision adjusted over five signatures within each comparison family. 

## Checks and included files

The tested run matched reference coordinates before CSV serialization and the revision Score_Stats p-values. The optional selected-cell UMAP matched in memory.

The tested environment used Python 3.8.8, anndata 0.9.2, numpy 1.24.3, pandas 2.0.3, scipy 1.10.1 and Matplotlib; the optional UMAP used Scanpy 1.9.8. Results may vary across environments.

`DE_UMAP_cells.csv` is a copy of the tested output for 6,392 cells. `UMAP1` and `UMAP2` are transferred reference coordinates; the `secondary_UMAP` columns are from the separately computed selected-cell embedding.

`DE_reference_UMAP_preview.pdf` shows reference coordinates colored by ActSum. It resembles manuscript Figure 2 D/E, but has extra sparse outliers and different colors.