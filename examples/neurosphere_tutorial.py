#!/usr/bin/env python
"""The tricycle vignette, in Python.

A step-by-step port of the vignette of the R/Bioconductor package tricycle
(Zheng et al., 2022) using the bundled mouse neurosphere example data. Run it
from the repository root::

    python examples/neurosphere_tutorial.py [output-directory]

Figures are written to ``docs/img`` by default (they illustrate the
documentation).
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import pycycle as pc

logging.basicConfig(level=logging.INFO, format="%(message)s")
out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("docs/img")
out_dir.mkdir(parents=True, exist_ok=True)


def save(fig, name: str) -> None:
    fig.savefig(out_dir / name, dpi=200)
    plt.close(fig)


# 1. Data: log-normalised expression of 400 mouse neurosphere cells ----------
adata = pc.datasets.neurosphere_example()
print(adata)

# 2. Project into the pre-learned cell cycle embedding -----------------------
pc.project_cycle_space(adata)  # -> adata.obsm["tricycleEmbedding"]

# 3. Infer the cell cycle position theta in [0, 2*pi] ------------------------
pc.estimate_cycle_position(adata)  # -> adata.obs["tricyclePosition"]

# 4. Assess: embedding coloured by position, with the cyclic legend ----------
fig = plt.figure(figsize=(7.5, 4), layout="constrained")
grid = fig.add_gridspec(1, 2, width_ratios=[1, 0.42])
ax = fig.add_subplot(grid[0])
pc.plot_emb_circle_scale(adata, point_size=3.5, point_alpha=0.9, ax=ax)
ax.set_xlabel("Projected PC1")
ax.set_ylabel("Projected PC2")
pc.circle_scale_legend(
    text_size=3.2, alpha=0.9, add_stage_label=True, ax=fig.add_subplot(grid[1], projection="polar")
)
save(fig, "embedding.png")

# 5. Assess: a marker gene as a function of position -------------------------
top2a = adata[:, adata.var["Gene"] == "Top2a"].X.toarray().ravel()
fit = pc.fit_periodic_loess(
    adata.obs["tricyclePosition"],
    top2a,
    plot=True,
    x_lab="Cell cycle position θ",
    y_lab="log2(Top2a)",
    fig_title=f"Expression of Top2a along θ (n={adata.n_obs})",
)
print(f"Top2a periodic loess R^2 = {fit.rsquared:.3f}")
save(fit.fig, "top2a_loess.png")

# 6. Diagnostic for UMI data --------------------------------------------------
diag = pc.diagnose_totalumi(adata.obs["tricyclePosition"], adata.obs["TotalUMIs"])
print(f"total-UMI diagnostic passed: {diag.passed} (peak - valley = {diag.difference:.2f})")
save(diag.fig, "diagnose_totalumi.png")

# 7. Alternative: discrete stages (Schwabe et al. 2020; not the tricycle method)
pc.estimate_schwabe_stage(adata, gene_names="Gene", gene_type="symbol")
print(adata.obs["CCStage"].value_counts(dropna=False))

# 8. Kernel density of theta, by sample and by stage -------------------------
theta = adata.obs["tricyclePosition"]
fig = plt.figure(figsize=(10, 3.6), layout="constrained")
pc.plot_ccposition_den(
    theta, adata.obs["sample"], "sample", bw=10, fig_title="Kernel density of θ",
    ax=fig.add_subplot(1, 2, 1),
)  # fmt: skip
pc.plot_ccposition_den(
    theta, adata.obs["CCStage"], "CCStage", bw=10, type="circular",
    fig_title="Kernel density of θ", ax=fig.add_subplot(1, 2, 2, projection="polar"),
)  # fmt: skip
save(fig, "density.png")

# 9. Learn a new reference from GO cell cycle genes --------------------------
gocc = pc.run_pca_cc_genes(adata)  # new AnnData restricted to GO:0007049 genes
new_ref = pc.get_rotation(gocc, "PCA").iloc[:, :2].copy()

# The sign of a principal component is arbitrary (in R it even changes with the
# random seed), and a flipped PC reverses the direction of theta. Orient the new
# components like the default reference before using them.
default_ref = pc.datasets.neuro_ref().set_index("ensembl")
shared = new_ref.index.intersection(default_ref.index)
for new, old in (("PC1", "pc1.rot"), ("PC2", "pc2.rot")):
    if np.corrcoef(new_ref.loc[shared, new], default_ref.loc[shared, old])[0, 1] < 0:
        new_ref[new] *= -1

pc.estimate_cycle_position(
    adata, ref=new_ref, embedding_key="tricycleEmbedding2", key_added="tricyclePosition2"
)
rho = pc.circular_correlation(theta, adata.obs["tricyclePosition2"])
print(f"circular correlation between default and re-learned positions: {rho:.3f}")
fig, ax = plt.subplots(figsize=(4, 3.6), layout="constrained")
ax.scatter(theta, adata.obs["tricyclePosition2"], s=6, color="black", alpha=0.6, linewidths=0)
ticks = np.arange(5) * np.pi / 2
labels = ["0", "0.5π", "π", "1.5π", "2π"]
ax.set(xticks=ticks, yticks=ticks, xticklabels=labels, yticklabels=labels,
       xlabel="Original θ", ylabel="New θ",
       title=f"Comparison of two θ (n={adata.n_obs})")  # fmt: skip
save(fig, "new_reference.png")
