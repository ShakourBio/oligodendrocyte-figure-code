# Figure 3H: ssGSEA

This folder scores the included scATAC-seq and H3K27ac/H3K27me3 nanoCUT&Tag RPKM matrices. The matrices are already normalized; the code does not generate RPKM or the original Prism plots.

## Run

Use Python 3.8.8, pandas 2.0.3 and gseapy 1.1.2. From this folder:

    python Figure3H_ssGSEA.py "inputs/ATAC-seq_Human_RPKM_ssGSEA.csv" "inputs/First version of the signature_all_three_Day1.gmt" "results/ATAC"

For the other assays, substitute their CSV and use a separate output directory. Each run writes Ssgsea_enrichment_scores_ES.csv with Name, Term, ES and NES; an existing file of that name can be overwritten.

## Calculation

The script adapts the Goncalo_Human cells in ssGSEA.ipynb. It averages duplicate gene symbols and runs gseapy ssGSEA with rank normalization, zero permutations and gene-set sizes 15–15000. The GMT contains the Age, Myelination, Immune and Stress/Death signatures.

## Reference tables

The reference folder contains historical result tables and a Prism plot. In ATAC Stress, the historical row order mixes OPC and MOL labels. For H3K27me3 Myelination, CSC and BA4 are swapped between groups; the H3K27me3 plot p-values also differ from the paired values in its result CSV.

Figure3H_audit_reference.py reports the historical row-order pairs and paired tests; it does not define biological pairing. Run it with python Figure3H_audit_reference.py and SciPy 1.10.1.

## Tables and plots

Figure_3H.xlsx groups scores by track label. plots/ contains separate Prism exports using paired and ordinary unpaired (equal-variance) two-sided t tests. P-values are nominal; black bars mark medians.

OPC and MOL are population tracks; BA4 and CSC are regions. Contributor overlap is unknown, so the comparisons do not establish donor-level pairing or independence.