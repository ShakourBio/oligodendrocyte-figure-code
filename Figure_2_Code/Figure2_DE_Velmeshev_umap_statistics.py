# Figure 2 D/E Velmeshev UMAP and statistics companion
# Inputs are outputs of Figure2_DE_Velmeshev_matrix_to_values.py plus the
# combined all-age reference H5AD. Reference UMAP is transferred by cell ID;
# it is not recalculated. Optional secondary selected-cell UMAP uses stored PCs.
# Statistical helpers below are from New_Velmesh.ipynb cell [4]; secondary
# UMAP helper is from cell [6]. See README for scope and validation.
from __future__ import annotations
import argparse, itertools, math
from pathlib import Path
from typing import Dict
import numpy as np
import pandas as pd
import anndata as ad
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
RANDOM_SEED = 42
N_PCS_FOR_SELECTED_UMAP = 30
N_NEIGHBORS_SELECTED_UMAP = 50
SELECTED_UMAP_MIN_DIST = 0.55

def hedges_g_unpaired(adult: np.ndarray, pediatric: np.ndarray) -> float:
    adult = np.asarray(adult, dtype=float)
    pediatric = np.asarray(pediatric, dtype=float)
    df = adult.size + pediatric.size - 2
    if df <= 0:
        return np.nan
    pooled_variance = (
        (adult.size - 1) * np.var(adult, ddof=1)
        + (pediatric.size - 1) * np.var(pediatric, ddof=1)
    ) / df
    if not np.isfinite(pooled_variance) or pooled_variance <= 0:
        return np.nan
    d = (adult.mean() - pediatric.mean()) / math.sqrt(pooled_variance)
    correction = 1.0 - 3.0 / (4.0 * df - 1.0)
    return float(d * correction)

def exact_unpaired_permutation_p(
    values: np.ndarray,
    adult_mask: np.ndarray,
) -> float:
    values = np.asarray(values, dtype=float)
    adult_mask = np.asarray(adult_mask, dtype=bool)
    observed = abs(values[adult_mask].mean() - values[~adult_mask].mean())
    extreme = 0
    total = 0
    for adult_indices in itertools.combinations(
        range(values.size), int(adult_mask.sum())
    ):
        perm = np.zeros(values.size, dtype=bool)
        perm[list(adult_indices)] = True
        difference = abs(values[perm].mean() - values[~perm].mean())
        extreme += int(difference >= observed - 1e-12)
        total += 1
    if total != 21:
        raise RuntimeError(f"Expected 21 age-label allocations, observed {total}.")
    return extreme / total

def cell_level_marker_test(
    adata: ad.AnnData,
    score: str,
    group_column: str,
    group_1: str,
    group_2: str,
) -> Dict[str, float]:
    """
    Seurat/Scanpy FindMarkers-style cell-level Wilcoxon rank-sum comparison.

    Group 2 is the numerator/directional group, matching the donor-level
    difference columns. This is descriptive cell-level association evidence,
    not the primary biological-replicate inference.
    """
    groups = adata.obs[group_column].astype(str)
    values_1 = adata.obs.loc[groups.eq(group_1), score].to_numpy(dtype=float)
    values_2 = adata.obs.loc[groups.eq(group_2), score].to_numpy(dtype=float)
    if values_1.size == 0 or values_2.size == 0:
        raise ValueError(
            f"{score}: empty cell-level group for {group_1}/{group_2}."
        )
    test = stats.mannwhitneyu(
        values_2,
        values_1,
        alternative="two-sided",
        method="asymptotic",
        use_continuity=True,
    )
    u_statistic = float(test.statistic)
    auc = u_statistic / float(values_2.size * values_1.size)
    return {
        "N_group_1_cells": int(values_1.size),
        "N_group_2_cells": int(values_2.size),
        "Cell_group_1_mean": float(values_1.mean()),
        "Cell_group_2_mean": float(values_2.mean()),
        "Cell_difference_group2_minus_group1": float(
            values_2.mean() - values_1.mean()
        ),
        "Cell_group_1_median": float(np.median(values_1)),
        "Cell_group_2_median": float(np.median(values_2)),
        "Cell_Wilcoxon_U": u_statistic,
        "Cell_AUC_group2_over_group1": float(auc),
        "Cell_rank_biserial_group2_over_group1": float(2.0 * auc - 1.0),
        "Cell_Wilcoxon_P": (
            float(test.pvalue) if np.isfinite(test.pvalue) else 1.0
        ),
    }

def add_selected_cell_umap(adata: ad.AnnData) -> None:
    available_pcs = int(adata.obsm["X_pca_ref"].shape[1])
    n_pcs = min(N_PCS_FOR_SELECTED_UMAP, available_pcs)
    n_neighbors = min(N_NEIGHBORS_SELECTED_UMAP, adata.n_obs - 1)
    sc.pp.neighbors(
        adata,
        use_rep="X_pca_ref",
        n_pcs=n_pcs,
        n_neighbors=n_neighbors,
        random_state=RANDOM_SEED,
        key_added="neighbors_sel",
    )
    sc.tl.umap(
        adata,
        neighbors_key="neighbors_sel",
        min_dist=SELECTED_UMAP_MIN_DIST,
        spread=1.0,
        random_state=RANDOM_SEED,
    )
    adata.obsm["X_umap_sel"] = np.asarray(adata.obsm.pop("X_umap"), dtype=np.float32)
    if "umap" in adata.uns:
        adata.uns["umap_sel"] = adata.uns.pop("umap")

    # The graph is not needed downstream and can make the combined H5AD much larger.
    neighbor_info = adata.uns.pop("neighbors_sel")
    for key in (
        neighbor_info.get("connectivities_key", "neighbors_sel_connectivities"),
        neighbor_info.get("distances_key", "neighbors_sel_distances"),
    ):
        if key in adata.obsp:
            del adata.obsp[key]
    adata.uns["selected_umap"] = {
        "input": "X_pca_ref",
        "n_pcs_used": int(n_pcs),
        "all_reference_pcs_retained": int(available_pcs),
        "n_neighbors": int(n_neighbors),
        "min_dist": float(SELECTED_UMAP_MIN_DIST),
        "random_seed": int(RANDOM_SEED),
        "age_or_group_used_in_embedding": False,
        "role": "secondary visualization; X_umap_ref is primary",
    }

def main():
    p = argparse.ArgumentParser(description="Reference UMAP transfer and donor/cell tests for D/E ActSum")
    p.add_argument("cell_csv", type=Path)
    p.add_argument("donor_csv", type=Path)
    p.add_argument("reference_h5ad", type=Path)
    p.add_argument("outdir", type=Path, help="new output directory; never overwritten")
    p.add_argument("--secondary", action="store_true", help="also recompute the secondary PC-anchored UMAP")
    args = p.parse_args()
    if args.outdir.exists():
        raise FileExistsError(str(args.outdir))
    c = pd.read_csv(args.cell_csv, dtype={"Cell": str, "Individual": str})
    d = pd.read_csv(args.donor_csv, dtype={"Individual": str})
    keys = ["Individual", "Age_group", "Lineage"]
    if not set(keys + ["Cell", "ActSum"]).issubset(c.columns) or not set(keys + ["Donor_mean"]).issubset(d.columns):
        raise ValueError("Missing required score or metadata columns")
    if c["Cell"].duplicated().any() or c[keys + ["Cell"]].isna().any().any() or d[keys].isna().any().any():
        raise ValueError("Missing metadata or duplicate cell IDs")
    if set(c["Lineage"]) != {"OL", "OPC"} or set(c["Age_group"]) != {"Pediatric", "Adult"}:
        raise ValueError("Expected OL/OPC and Pediatric/Adult")
    c["ActSum"] = pd.to_numeric(c["ActSum"], errors="raise")
    d["Donor_mean"] = pd.to_numeric(d["Donor_mean"], errors="raise")
    if not np.isfinite(c["ActSum"]).all() or not np.isfinite(d["Donor_mean"]).all():
        raise ValueError("Scores must be finite")
    means = c.groupby(keys, observed=True)["ActSum"].mean().reset_index(name="cell_mean")
    check = means.merge(d[keys + ["Donor_mean"]], on=keys, how="outer", validate="one_to_one", indicator=True)
    if not check["_merge"].eq("both").all() or not np.allclose(check["cell_mean"], check["Donor_mean"], rtol=1e-10, atol=1e-8):
        raise ValueError("Cell and donor scores are inconsistent")
    # Transfer the common reference embedding by unique cell ID, not by row order.
    ref = ad.read_h5ad(args.reference_h5ad, backed="r")
    try:
        if not ref.obs_names.is_unique or "X_umap" not in ref.obsm:
            raise ValueError("Reference needs unique cell IDs and X_umap")
        idx = ref.obs_names.get_indexer(c["Cell"])
        if np.any(idx < 0):
            raise ValueError("Selected cells missing from reference")
        xy = np.asarray(ref.obsm["X_umap"])[idx, :]
        if xy.shape != (len(c), 2) or not np.isfinite(xy).all():
            raise ValueError("Reference UMAP must contain finite two-dimensional coordinates")
        c["UMAP1"], c["UMAP2"] = xy[:, 0], xy[:, 1]
        if args.secondary:
            global sc
            import scanpy as sc
            if "X_pca" not in ref.obsm:
                raise ValueError("Secondary UMAP requires stored reference PCs")
            work = ad.AnnData(obs=pd.DataFrame(index=pd.Index(c["Cell"], name="Cell")))
            work.obsm["X_pca_ref"] = np.asarray(ref.obsm["X_pca"])[idx, :].copy()
            add_selected_cell_umap(work)
            c["secondary_UMAP1"] = work.obsm["X_umap_sel"][:, 0]
            c["secondary_UMAP2"] = work.obsm["X_umap_sel"][:, 1]
    finally:
        ref.file.close()
    # Each donor is a biological replicate; cell tests are descriptive only.
    rows = []
    for lineage in ("OL", "OPC"):
        g = d.loc[d["Lineage"].eq(lineage)].copy()
        adult_mask = g["Age_group"].eq("Adult").to_numpy()
        if len(g) != 7 or g["Individual"].nunique() != 7 or adult_mask.sum() != 2 or (~adult_mask).sum() != 5:
            raise ValueError("Expected seven unique donors: two adult, five pediatric")
        values = g["Donor_mean"].to_numpy(dtype=float)
        adult, pediatric = values[adult_mask], values[~adult_mask]
        row = {"Scope": lineage, "Group_1": "Pediatric", "Group_2": "Adult", "N_group_1_donors": len(pediatric), "N_group_2_donors": len(adult), "Group_1_mean": float(pediatric.mean()), "Group_2_mean": float(adult.mean()), "Difference_group2_minus_group1": float(adult.mean()-pediatric.mean()), "Effect_size_Hedges_g": hedges_g_unpaired(adult, pediatric), "Primary_exact_P": exact_unpaired_permutation_p(values, adult_mask), "Sensitivity_parametric_P": float(stats.ttest_ind(adult, pediatric, equal_var=False, nan_policy="omit").pvalue)}
        obs = ad.AnnData(obs=c.loc[c["Lineage"].eq(lineage)].set_index("Cell").copy())
        row.update(cell_level_marker_test(obs, "ActSum", "Age_group", "Pediatric", "Adult"))
        row["Cell_test_role"] = "descriptive; cells nested within donors"
        rows.append(row)
    # Only Age_Signature inputs are provided here. No FDR is reported: the
    # revision adjusted across five signatures within each comparison family.
    args.outdir.mkdir(parents=True, exist_ok=False)
    c.to_csv(args.outdir / "DE_umap_cells.csv", index=False)
    pd.DataFrame(rows).to_csv(args.outdir / "DE_age_statistics_unadjusted.csv", index=False)
    # A simple continuous-score preview on the common reference geometry; this
    # is not asserted to reproduce the final manuscript rendering.
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    vmin, vmax = float(c["ActSum"].min()), float(c["ActSum"].max())
    for ax, lineage in zip(axes, ("OL", "OPC")):
        q = c.loc[c["Lineage"].eq(lineage)]
        points = ax.scatter(q["UMAP1"], q["UMAP2"], c=q["ActSum"], s=3, cmap="viridis", vmin=vmin, vmax=vmax, rasterized=True)
        ax.set_title(lineage)
        ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
        ax.set_xlim(c["UMAP1"].min(), c["UMAP1"].max())
        ax.set_ylim(c["UMAP2"].min(), c["UMAP2"].max())
        ax.set_aspect("equal", adjustable="box")
    fig.colorbar(points, ax=axes.tolist(), label="Age signature ActSum")
    fig.suptitle("Common reference UMAP - preview")
    fig.savefig(args.outdir / "DE_reference_umap_preview.pdf", dpi=150)
    plt.close(fig)
    print("Wrote", args.outdir)

if __name__ == "__main__":
    main()
