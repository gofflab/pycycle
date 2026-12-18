#!/usr/bin/env python
"""Report the observed differences between pycycle and R tricycle.

Recomputes every quantity for which reference output of the R package exists
(``tests/fixtures/r_reference``) and prints, as a Markdown table, the largest
absolute difference per quantity. The table in ``docs/validation.md`` is the
output of this script.

Usage::

    python tools/r_reference/parity_report.py [reference-dir]
"""

from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import pycycle as pc
from pycycle._io import read_csv_exact

REPO = Path(__file__).resolve().parents[2]
STAGES = ["G1.S", "S", "G2", "G2.M", "M.G1"]


def main(directory: Path) -> None:
    manifest = json.loads((directory / "manifest.json").read_text())
    cases = manifest["cases"]

    def table(name: str) -> pd.DataFrame:
        return read_csv_exact(directory / cases[name]["file"])

    def matrix(name: str) -> np.ndarray:
        return table(name).iloc[:, 1:].to_numpy(dtype=float)

    rows: list[tuple[str, str, str]] = []

    def add(quantity: str, r_call: str, value: float | str) -> None:
        text = value if isinstance(value, str) else f"{value:.1e}"
        rows.append((quantity, f"`{r_call}`", text))

    def maxabs(a, b) -> float:
        return float(np.max(np.abs(np.asarray(a, dtype=float) - np.asarray(b, dtype=float))))

    def same_labels(a, b) -> str:
        la = [None if pd.isna(v) else str(v) for v in a]
        lb = [None if pd.isna(v) else str(v) for v in b]
        n_diff = sum(x != y for x, y in zip(la, lb, strict=True))
        return "identical" if n_diff == 0 else f"{n_diff} of {len(la)} differ"

    adata = pc.datasets.neurosphere_example()
    genes = list(adata.var_names)
    symbols = adata.var["Gene"].tolist()
    X = adata.X

    # --- projection --------------------------------------------------------
    pc.estimate_cycle_position(adata)
    emb = adata.obsm["tricycleEmbedding"]
    theta = adata.obs["tricyclePosition"].to_numpy()
    add("Embedding, default", "project_cycle_space(x)", maxabs(emb, matrix("projection_default")))
    out = pc.project_cycle_space(X, gene_names=symbols, gene_type="symbol")
    add(
        "Embedding, gene symbols", "gname.type = 'SYMBOL'", maxabs(out, matrix("projection_symbol"))
    )
    out = pc.project_cycle_space(
        X, gene_names=[s.upper() for s in symbols], gene_type="symbol", species="human"
    )
    add(
        "Embedding, human symbols",
        "species = 'human'",
        maxabs(out, matrix("projection_human_symbol")),
    )
    if "projection_human_ensembl" in cases:
        ids = table("pseudo_human_ensembl")["gname"].tolist()
        out = pc.project_cycle_space(X, gene_names=ids, species="human")
        add(
            "Embedding, human Ensembl",
            "species = 'human'",
            maxabs(out, matrix("projection_human_ensembl")),
        )
    sub = adata[:137, ::2].copy()
    pc.project_cycle_space(sub)
    add("Embedding, cell and gene subset", "project_cycle_space(x[i, j])",
        maxabs(sub.obsm["tricycleEmbedding"], matrix("projection_subset")))  # fmt: skip
    ref = table("custom_ref").set_index("gene")
    out = pc.project_cycle_space(X, gene_names=genes, ref=ref)
    add(
        "Embedding, custom reference",
        "ref.m = custom",
        maxabs(out, matrix("projection_custom_ref")),
    )
    dup = table("duplicated_symbols")["gname"].tolist()
    out = pc.project_cycle_space(X, gene_names=dup, gene_type="symbol")
    add(
        "Embedding, duplicated gene names",
        "gname = dup",
        maxabs(out, matrix("projection_duplicated_symbols")),
    )

    # --- position ----------------------------------------------------------
    pos = table("position")
    add("Position θ", "estimate_cycle_position(x)", maxabs(theta, pos["tricyclePosition"]))
    centred = pc.core.cycle_position(emb, 0.5, -0.3)
    add(
        "Position θ, custom centre",
        "center.pc1 = 0.5, center.pc2 = -0.3",
        maxabs(centred, pos["centered"]),
    )

    # --- loess -------------------------------------------------------------
    variants = {
        "top2a_default": ("fit_periodic_loess(theta, y)", {}),
        "top2a_span05_len50": ("span = 0.5, length.out = 50", {"span": 0.5, "length_out": 50}),
        "top2a_degree1": ("degree = 1", {"degree": 1}),
        "top2a_symmetric": ("family = 'symmetric'", {"family": "symmetric"}),
        "top2a_symmetric_iter2": ("family = 'symmetric', iterations = 2",
                                  {"family": "symmetric", "iterations": 2}),
        "gene1_default": ("fit_periodic_loess(theta, y2)", {}),
    }  # fmt: skip
    for name, (call, kwargs) in variants.items():
        fit_ref = table(f"loess_{name}_fit")
        fit = pc.fit_periodic_loess(theta, fit_ref["y"].to_numpy(), **kwargs)
        worst = max(
            maxabs(fit.fitted, fit_ref["fitted"]),
            maxabs(fit.residual, fit_ref["residual"]),
            maxabs(fit.pred_df["y"], table(f"loess_{name}_pred")["y"]),
            abs(fit.rsquared - float(cases[f"loess_{name}_fit"]["rsquared"])),
        )
        add(f"Periodic loess ({name})", call, worst)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        diag = pc.diagnose_totalumi(theta, adata.obs["TotalUMIs"], plot=False)
    add("Total-UMI diagnostic fit", "diagnose_totalumi(theta, umis)",
        max(maxabs(diag.fitted, table("diagnose_totalumi_fit")["fitted"]),
            maxabs(diag.pred_df["y"], table("diagnose_totalumi_pred")["y"])))  # fmt: skip

    # --- stages ------------------------------------------------------------
    stage_ref = table("schwabe_stage")
    sym = {"gene_names": symbols, "gene_type": "symbol"}
    add("Schwabe stage", "gname.type = 'SYMBOL'",
        same_labels(pc.estimate_schwabe_stage(X, **sym), stage_ref["symbol"]))  # fmt: skip
    add("Schwabe stage, per batch", "batch.v = 'sample'",
        same_labels(pc.estimate_schwabe_stage(X, batch=adata.obs["sample"].tolist(), **sym),
                    stage_ref["batch"]))  # fmt: skip
    add("Schwabe stage, thresholds", "corThres = 0.3, tolerance = 0.1",
        same_labels(pc.estimate_schwabe_stage(X, cor_threshold=0.3, tolerance=0.1, **sym),
                    stage_ref["strict"]))  # fmt: skip
    if "ensembl" in stage_ref:
        add("Schwabe stage, Ensembl IDs", "gname.type = 'ENSEMBL'",
            same_labels(pc.estimate_schwabe_stage(X, gene_names=genes), stage_ref["ensembl"]))  # fmt: skip

    # --- density, palette, correlation --------------------------------------
    den = pc.ccposition_density(theta, adata.obs["sample"])
    add("Kernel density by sample", "plot_ccposition_den(theta, sample)",
        max(maxabs(den.overall["y"], table("density_sample_bw30_overall")["y"]),
            maxabs(den.stratified["y"], table("density_sample_bw30_stratified")["y"])))  # fmt: skip
    den = pc.ccposition_density(theta, adata.obs["sample"], bw=10, weighted=True)
    add("Kernel density, weighted", "bw = 10, weighted = TRUE",
        maxabs(den.stratified["y"], table("density_sample_bw10_weighted_stratified")["y"]))  # fmt: skip
    stage = pd.Categorical(stage_ref["symbol"], categories=STAGES)
    den = pc.ccposition_density(theta, stage, bw=10)
    add("Kernel density by stage", "plot_ccposition_den(theta, CCStage)",
        maxabs(den.stratified["y"], table("density_stage_bw10_stratified")["y"]))  # fmt: skip
    n_diff = sum(
        a != b for a, b in zip(pc.pl.cyclic_colors(), table("cyclic_palette")["color"], strict=True)
    )
    add("Cyclic palette, 500 colours", "colorRampPalette(hue.colors)(500)",
        "identical" if n_diff == 0 else f"{n_diff} differ")  # fmt: skip
    cc = table("circular_correlation")
    add("Circular correlation", "circular::cor.circular(x, y)",
        abs(pc.circular_correlation(cc["x"], cc["y"]) - float(cases["circular_correlation"]["value"])))  # fmt: skip

    # --- PCA ---------------------------------------------------------------
    def pca_diff(scores, rotation, name, n=None):
        r_scores, r_rot = matrix(f"{name}_scores"), matrix(f"{name}_rotation")
        signs = np.sign((rotation * r_rot).sum(axis=0))
        sl = slice(None) if n is None else slice(0, n)
        return max(maxabs((scores * signs)[:, sl], r_scores[:, sl]),
                   maxabs((rotation * signs)[:, sl], r_rot[:, sl]))  # fmt: skip

    res = pc.core.pca_top_variable(X[:, :800], n_top=500, n_comps=20)
    add("PCA, all 20 PCs, R exact solver", "runPCA(BSPARAM = ExactParam())",
        pca_diff(res.scores, res.rotation, "pca_direct_exact"))  # fmt: skip
    add("PCA, PC1-2, R default solver", "runPCA() (IRLBA)",
        pca_diff(res.scores, res.rotation, "pca_direct", 2))  # fmt: skip
    add("PCA, all 20 PCs, R default solver", "runPCA() (IRLBA)",
        pca_diff(res.scores, res.rotation, "pca_direct"))  # fmt: skip
    if "pca_cc_genes_scores" in cases:
        gocc = pc.run_pca_cc_genes(adata)
        rot = pc.get_rotation(gocc, "PCA").to_numpy()
        add("GO cell cycle PCA, PC1-2", "run_pca_cc_genes(x)",
            pca_diff(gocc.obsm["PCA"], rot, "pca_cc_genes", 2))  # fmt: skip
        add("GO cell cycle PCA, all 20 PCs", "run_pca_cc_genes(x)",
            pca_diff(gocc.obsm["PCA"], rot, "pca_cc_genes"))  # fmt: skip
        add("GO cell cycle gene subset", "rownames(run_pca_cc_genes(x))",
            "identical" if list(gocc.var_names) == table("pca_cc_genes_subset")["gene"].tolist()
            else "differs")  # fmt: skip

        if "position_new_reference" in cases:
            new_ref = pc.get_rotation(gocc, "PCA").iloc[:, :2]
            r_rot2 = table("pca_cc_genes_rotation").set_index("gene").iloc[:, :2]
            signs2 = np.sign((new_ref.to_numpy() * r_rot2.loc[new_ref.index].to_numpy()).sum(0))
            theta2 = pc.estimate_cycle_position(X, gene_names=adata.var_names, ref=new_ref * signs2)
            expected = table("position_new_reference")["tricyclePosition"].to_numpy()
            add("Position θ on the re-learned reference", "estimate_cycle_position(x, ref.m = new)",
                float(np.abs(np.angle(np.exp(1j * (theta2 - expected)))).max()))  # fmt: skip
    if "human_ensembl" in stage_ref.columns:
        ids = table("pseudo_human_ensembl")["gname"].tolist()
        add("Schwabe stage, human Ensembl IDs", "species = 'human'",
            same_labels(pc.estimate_schwabe_stage(X, gene_names=ids, species="human"),
                        stage_ref["human_ensembl"]))  # fmt: skip

    packages = manifest["packages"]
    print(f"Reference: tricycle {packages['tricycle']}, {manifest['r_version']}; "
          f"pycycle {pc.__version__}, NumPy {np.__version__}.\n")  # fmt: skip
    print("| Quantity | R call | Largest absolute difference |")
    print("|---|---|---|")
    for quantity, call, value in rows:
        print(f"| {quantity} | {call} | {value} |")
    if manifest.get("skipped"):
        print("\nNot generated in this reference set: " + ", ".join(manifest["skipped"]))


if __name__ == "__main__":
    default = REPO / "tests" / "fixtures" / "r_reference"
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else default)
