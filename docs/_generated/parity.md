Reference: tricycle 1.18.0, R version 4.5.3 (2026-03-11); pycycle 0.1.0, NumPy 2.5.3.

| Quantity | R call | Largest absolute difference |
|---|---|---|
| Embedding, default | `project_cycle_space(x)` | 1.6e-14 |
| Embedding, gene symbols | `gname.type = 'SYMBOL'` | 1.6e-14 |
| Embedding, human symbols | `species = 'human'` | 1.6e-14 |
| Embedding, human Ensembl | `species = 'human'` | 1.8e-14 |
| Embedding, cell and gene subset | `project_cycle_space(x[i, j])` | 4.4e-15 |
| Embedding, custom reference | `ref.m = custom` | 1.4e-14 |
| Embedding, duplicated gene names | `gname = dup` | 1.2e-14 |
| Position θ | `estimate_cycle_position(x)` | 1.8e-15 |
| Position θ, custom centre | `center.pc1 = 0.5, center.pc2 = -0.3` | 2.7e-15 |
| Periodic loess (top2a_default) | `fit_periodic_loess(theta, y)` | 3.8e-15 |
| Periodic loess (top2a_span05_len50) | `span = 0.5, length.out = 50` | 4.9e-15 |
| Periodic loess (top2a_degree1) | `degree = 1` | 5.3e-15 |
| Periodic loess (top2a_symmetric) | `family = 'symmetric'` | 3.1e-15 |
| Periodic loess (top2a_symmetric_iter2) | `family = 'symmetric', iterations = 2` | 5.3e-15 |
| Periodic loess (gene1_default) | `fit_periodic_loess(theta, y2)` | 4.4e-16 |
| Total-UMI diagnostic fit | `diagnose_totalumi(theta, umis)` | 1.8e-14 |
| Schwabe stage | `gname.type = 'SYMBOL'` | identical |
| Schwabe stage, per batch | `batch.v = 'sample'` | identical |
| Schwabe stage, thresholds | `corThres = 0.3, tolerance = 0.1` | identical |
| Schwabe stage, Ensembl IDs | `gname.type = 'ENSEMBL'` | identical |
| Kernel density by sample | `plot_ccposition_den(theta, sample)` | 8.9e-16 |
| Kernel density, weighted | `bw = 10, weighted = TRUE` | 1.9e-16 |
| Kernel density by stage | `plot_ccposition_den(theta, CCStage)` | 6.7e-16 |
| Cyclic palette, 500 colours | `colorRampPalette(hue.colors)(500)` | identical |
| Circular correlation | `circular::cor.circular(x, y)` | 2.2e-16 |
| PCA, all 20 PCs, R exact solver | `runPCA(BSPARAM = ExactParam())` | 2.9e-13 |
| PCA, PC1-2, R default solver | `runPCA() (IRLBA)` | 7.6e-14 |
| PCA, all 20 PCs, R default solver | `runPCA() (IRLBA)` | 1.6e-05 |
| GO cell cycle PCA, PC1-2 | `run_pca_cc_genes(x)` | 2.7e-14 |
| GO cell cycle PCA, all 20 PCs | `run_pca_cc_genes(x)` | 9.9e-06 |
| GO cell cycle gene subset | `rownames(run_pca_cc_genes(x))` | identical |
| Position θ on the re-learned reference | `estimate_cycle_position(x, ref.m = new)` | 4.9e-15 |
| Schwabe stage, human Ensembl IDs | `species = 'human'` | identical |
