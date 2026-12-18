#!/usr/bin/env Rscript
# Generate the reference output used by pycycle's regression tests.
#
# Every table written by this script is the output of the ORIGINAL
# R/Bioconductor package tricycle (Zheng et al. 2022, Genome Biology 23:41)
# run on the example mouse neurosphere dataset that ships with that package.
# The Python test-suite (tests/regression) recomputes each quantity with
# pycycle and asserts numerical agreement.
#
# Usage:
#   Rscript tools/r_reference/generate_reference.R [output-dir]
#
# The default output directory is tests/fixtures/r_reference. Floating-point
# numbers are written with 17 significant digits ("%.17g") so that IEEE-754
# doubles round-trip exactly between R and Python.
#
# Cases that need the Bioconductor annotation packages org.Mm.eg.db /
# org.Hs.eg.db are skipped (and recorded as skipped in manifest.json) when
# those packages are not installed.

suppressPackageStartupMessages({
    library(tricycle)
    library(SingleCellExperiment)
    library(circular)
    library(scater)
    library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[[1]] else file.path("tests", "fixtures", "r_reference")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

has_mm <- requireNamespace("org.Mm.eg.db", quietly = TRUE)
has_hs <- requireNamespace("org.Hs.eg.db", quietly = TRUE)

## --------------------------------------------------------------------------
## helpers
## --------------------------------------------------------------------------
num <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", x))

fmt_df <- function(df) {
    for (j in seq_along(df)) {
        if (is.double(df[[j]])) df[[j]] <- num(df[[j]])
        if (is.factor(df[[j]])) df[[j]] <- as.character(df[[j]])
    }
    df
}

cases <- list()
write_case <- function(name, df, description, call, ...) {
    file <- paste0(name, ".csv")
    write.table(fmt_df(df), file = file.path(out_dir, file), sep = ",", quote = TRUE,
                row.names = FALSE, col.names = TRUE, na = "NA", qmethod = "double")
    cases[[name]] <<- c(list(file = file, description = description, call = call,
                             nrow = nrow(df)), list(...))
    invisible(NULL)
}
skipped <- list()
skip_case <- function(name, reason) skipped[[name]] <<- reason

quiet <- function(expr) suppressMessages(expr)
mat_df <- function(m, id = "cell") {
    df <- data.frame(rownames(m), as.data.frame(m, optional = TRUE),
                     check.names = FALSE, stringsAsFactors = FALSE)
    names(df)[1] <- id
    rownames(df) <- NULL
    df
}

## --------------------------------------------------------------------------
## data
## --------------------------------------------------------------------------
data(neurosphere_example, package = "tricycle")
data(neuroRef, package = "tricycle")
data(RevelioGeneList, package = "tricycle")
sce <- neurosphere_example
logcounts.m <- assay(sce, "logcounts")
symbols <- rowData(sce)$Gene
cells <- colnames(sce)

## --------------------------------------------------------------------------
## A. project_cycle_space
## --------------------------------------------------------------------------
sce <- quiet(project_cycle_space(sce))
emb <- reducedDim(sce, "tricycleEmbedding")
write_case("projection_default", mat_df(emb),
           "Default projection: mouse, Ensembl IDs, internal neuroRef reference.",
           "project_cycle_space(neurosphere_example)",
           n_projection_genes = nrow(attr(emb, "rotation")))
write_case("projection_default_rotation",
           mat_df(attr(emb, "rotation"), id = "gene"),
           "The 'rotation' attribute of the default projection.",
           "attr(reducedDim(project_cycle_space(neurosphere_example), 'tricycleEmbedding'), 'rotation')")

emb_sym <- quiet(project_cycle_space(logcounts.m, gname = symbols, gname.type = "SYMBOL"))
write_case("projection_symbol", mat_df(emb_sym),
           "Matrix input with mouse gene symbols supplied through gname.",
           "project_cycle_space(logcounts, gname = Gene, gname.type = 'SYMBOL')",
           n_projection_genes = nrow(attr(emb_sym, "rotation")))

emb_hs <- quiet(project_cycle_space(logcounts.m, gname = toupper(symbols),
                                    gname.type = "SYMBOL", species = "human"))
write_case("projection_human_symbol", mat_df(emb_hs),
           "Human mode with (upper-cased) gene symbols.",
           "project_cycle_space(logcounts, gname = toupper(Gene), gname.type = 'SYMBOL', species = 'human')",
           n_projection_genes = nrow(attr(emb_hs, "rotation")))

# subset of cells and genes: the centring depends on the cells supplied and
# the projection on the genes found
cell_idx <- seq_len(137)
gene_idx <- seq(1, nrow(sce), by = 2)
emb_sub <- quiet(project_cycle_space(neurosphere_example[gene_idx, cell_idx]))
write_case("projection_subset", mat_df(reducedDim(emb_sub, "tricycleEmbedding")),
           "First 137 cells and every other gene (1-based genes 1, 3, 5, ...).",
           "project_cycle_space(neurosphere_example[seq(1, 1500, by = 2), 1:137])",
           n_projection_genes = nrow(attr(reducedDim(emb_sub, "tricycleEmbedding"), "rotation")))

# custom three-dimensional reference keyed by Ensembl ID
custom_ref <- cbind(D1 = neuroRef$pc2.rot, D2 = neuroRef$pc1.rot,
                    D3 = neuroRef$pc1.rot + neuroRef$pc2.rot)
rownames(custom_ref) <- neuroRef$ensembl
custom_ref <- custom_ref[rev(seq_len(300)), ]
write_case("custom_ref", mat_df(custom_ref, id = "gene"),
           "A custom reference matrix (input of projection_custom_ref).",
           "cbind(D1 = pc2.rot, D2 = pc1.rot, D3 = pc1.rot + pc2.rot)[300:1, ]")
emb_custom <- quiet(project_cycle_space(logcounts.m, ref.m = custom_ref))
write_case("projection_custom_ref", mat_df(emb_custom),
           "Projection onto the custom three-dimensional reference.",
           "project_cycle_space(logcounts, ref.m = custom_ref)",
           n_projection_genes = nrow(attr(emb_custom, "rotation")))

# duplicated gene names: R keeps the first match
dup_symbols <- symbols
ref_rows <- which(symbols %in% neuroRef$symbol)
dup_symbols[ref_rows[seq(2, 60, by = 2)]] <- dup_symbols[ref_rows[seq(1, 59, by = 2)]]
write_case("duplicated_symbols", data.frame(gname = dup_symbols),
           "Gene symbols with 30 reference genes overwritten by duplicates (input).",
           "see tools/r_reference/generate_reference.R")
emb_dup <- quiet(project_cycle_space(logcounts.m, gname = dup_symbols, gname.type = "SYMBOL"))
write_case("projection_duplicated_symbols", mat_df(emb_dup),
           "Projection with duplicated gene names; the first occurrence is used.",
           "project_cycle_space(logcounts, gname = dup_symbols, gname.type = 'SYMBOL')",
           n_projection_genes = nrow(attr(emb_dup, "rotation")))

if (has_hs) {
    # No human dataset ships with tricycle. To exercise the human Ensembl code
    # path we relabel the mouse genes with the human Ensembl ID of the
    # same-named human gene (where one exists).
    hs_ids <- suppressMessages(AnnotationDbi::mapIds(
        org.Hs.eg.db::org.Hs.eg.db, keys = toupper(symbols), column = "ENSEMBL",
        keytype = "SYMBOL", multiVals = "first"))
    hs_ids <- unname(hs_ids)
    hs_ids[is.na(hs_ids)] <- paste0("UNMAPPED_", which(is.na(hs_ids)))
    write_case("pseudo_human_ensembl", data.frame(gname = hs_ids),
               "Pseudo-human Ensembl IDs for the example genes (input).",
               "mapIds(org.Hs.eg.db, toupper(Gene), 'ENSEMBL', 'SYMBOL', multiVals = 'first')")
    emb_hse <- quiet(project_cycle_space(logcounts.m, gname = hs_ids, species = "human"))
    write_case("projection_human_ensembl", mat_df(emb_hse),
               "Human mode with Ensembl IDs mapped to symbols through org.Hs.eg.db.",
               "project_cycle_space(logcounts, gname = hs_ids, species = 'human')",
               n_projection_genes = nrow(attr(emb_hse, "rotation")))
} else {
    skip_case("projection_human_ensembl", "org.Hs.eg.db is not installed")
}

## --------------------------------------------------------------------------
## B. estimate_cycle_position
## --------------------------------------------------------------------------
sce <- quiet(estimate_cycle_position(sce))
theta <- sce$tricyclePosition
theta_mat <- quiet(estimate_cycle_position(logcounts.m))
stopifnot(identical(theta, theta_mat))
theta_centered <- quiet(estimate_cycle_position(sce, center.pc1 = 0.5, center.pc2 = -0.3))$tricyclePosition
write_case("position", data.frame(cell = cells, tricyclePosition = theta,
                                  centered = theta_centered),
           "Cell cycle position with the default centre and with centre (0.5, -0.3).",
           "estimate_cycle_position(x); estimate_cycle_position(x, center.pc1 = 0.5, center.pc2 = -0.3)")

## --------------------------------------------------------------------------
## C. estimate_Schwabe_stage
## --------------------------------------------------------------------------
stage_sym <- quiet(estimate_Schwabe_stage(logcounts.m, gname = symbols, gname.type = "SYMBOL"))
stage_batch <- quiet(estimate_Schwabe_stage(sce, batch.v = "sample", gname = symbols,
                                            gname.type = "SYMBOL"))$CCStage
stage_strict <- quiet(estimate_Schwabe_stage(logcounts.m, gname = symbols, gname.type = "SYMBOL",
                                             corThres = 0.3, tolerance = 0.1))
custom_stages <- lapply(RevelioGeneList, function(g) rownames(sce)[toupper(symbols) %in% g])
names(custom_stages) <- c("A", "B", "C", "D", "E")
custom_stages <- custom_stages[c("B", "C", "D", "E", "A")]
write_case("schwabe_custom_gene_list",
           do.call(rbind, lapply(names(custom_stages), function(s)
               data.frame(stage = s, gene = custom_stages[[s]]))),
           "A custom stage marker list keyed by Ensembl ID, in a rotated stage order (input).",
           "see tools/r_reference/generate_reference.R")
stage_custom <- quiet(estimate_Schwabe_stage(logcounts.m, cycleGene.l = custom_stages))
stage_df <- data.frame(cell = cells, symbol = stage_sym, batch = stage_batch,
                       strict = stage_strict, custom = stage_custom)
if (has_mm) {
    stage_df$ensembl <- quiet(estimate_Schwabe_stage(neurosphere_example, gname.type = "ENSEMBL",
                                                     species = "mouse"))$CCStage
    hs_stage_note <- NULL
} else {
    skip_case("schwabe_stage.ensembl", "org.Mm.eg.db is not installed")
}
if (has_hs && has_mm) {
    stage_df$human_ensembl <- quiet(estimate_Schwabe_stage(logcounts.m, gname = hs_ids,
                                                           gname.type = "ENSEMBL", species = "human"))
} else {
    skip_case("schwabe_stage.human_ensembl", "org.Hs.eg.db is not installed")
}
stage_df$human_symbol <- quiet(estimate_Schwabe_stage(logcounts.m, gname = toupper(symbols),
                                                      gname.type = "SYMBOL", species = "human"))
write_case("schwabe_stage", stage_df,
           paste("Five-stage assignment. Columns: symbol (gname.type = 'SYMBOL'), batch",
                 "(batch.v = 'sample'), strict (corThres = 0.3, tolerance = 0.1), custom",
                 "(cycleGene.l = custom list), human_symbol (species = 'human'), and, when the",
                 "annotation packages are installed, ensembl and human_ensembl."),
           "estimate_Schwabe_stage(...)", levels = names(RevelioGeneList),
           custom_levels = names(custom_stages))

## --------------------------------------------------------------------------
## D. fit_periodic_loess
## --------------------------------------------------------------------------
top2a <- as.numeric(logcounts.m[which(symbols == "Top2a"), ])
gene1 <- as.numeric(logcounts.m[1, ])
loess_variants <- list(
    top2a_default = list(y = top2a, args = list()),
    top2a_span05_len50 = list(y = top2a, args = list(span = 0.5, length.out = 50)),
    top2a_degree1 = list(y = top2a, args = list(degree = 1)),
    top2a_symmetric = list(y = top2a, args = list(family = "symmetric")),
    top2a_symmetric_iter2 = list(y = top2a, args = list(family = "symmetric", iterations = 2)),
    gene1_default = list(y = gene1, args = list())
)
loess_summary <- list()
for (nm in names(loess_variants)) {
    v <- loess_variants[[nm]]
    fit <- do.call(fit_periodic_loess, c(list(theta.v = theta, y = v$y), v$args))
    write_case(paste0("loess_", nm, "_fit"),
               data.frame(cell = cells, y = v$y, fitted = fit$fitted, residual = fit$residual),
               paste0("fit_periodic_loess fitted values and residuals (", nm, ")."),
               paste0("fit_periodic_loess(theta, y, ",
                      paste(names(v$args), unlist(v$args), sep = " = ", collapse = ", "), ")"),
               rsquared = num(fit$rsquared))
    write_case(paste0("loess_", nm, "_pred"), fit$pred.df,
               paste0("fit_periodic_loess pred.df (", nm, ")."), "fit$pred.df")
}

## --------------------------------------------------------------------------
## E. diagnose_totalumi
## --------------------------------------------------------------------------
diag_warnings <- character()
diag_messages <- character()
diag <- withCallingHandlers(
    diagnose_totalumi(theta, sce$TotalUMIs, plot = FALSE),
    warning = function(w) { diag_warnings <<- c(diag_warnings, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { diag_messages <<- c(diag_messages, conditionMessage(m)); invokeRestart("muffleMessage") })
px <- diag$pred.df$x; py <- diag$pred.df$y
write_case("diagnose_totalumi_fit",
           data.frame(cell = cells, totalumis = sce$TotalUMIs, fitted = diag$fitted,
                      residual = diag$residual),
           "diagnose_totalumi fitted values and residuals.",
           "diagnose_totalumi(theta, TotalUMIs, plot = FALSE)",
           rsquared = num(diag$rsquared),
           peak = num(max(py[(px > 0.75 * pi) & (px < 1.25 * pi)])),
           valley = num(min(py[(px > 1.35 * pi) & (px < 1.85 * pi)])),
           fraction_s_to_m = num(mean((theta > 0.5 * pi) & (theta < 1.8 * pi))),
           n_warnings = length(diag_warnings), messages = I(diag_messages))
write_case("diagnose_totalumi_pred", diag$pred.df, "diagnose_totalumi pred.df.", "diag$pred.df")

# a shifted centre makes the diagnostic fail, exercising the warning branches
theta_bad <- quiet(estimate_cycle_position(sce, center.pc1 = 6, center.pc2 = 3))$tricyclePosition
bad_warnings <- character()
diag_bad <- withCallingHandlers(
    quiet(diagnose_totalumi(theta_bad, sce$TotalUMIs, plot = FALSE)),
    warning = function(w) { bad_warnings <<- c(bad_warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
write_case("diagnose_totalumi_shifted",
           data.frame(cell = cells, theta = theta_bad, fitted = diag_bad$fitted),
           "diagnose_totalumi on positions computed with a badly shifted centre (6, 3).",
           "diagnose_totalumi(estimate_cycle_position(x, center.pc1 = 6, center.pc2 = 3)$tricyclePosition, TotalUMIs)",
           n_warnings = length(bad_warnings))

## --------------------------------------------------------------------------
## F. run_pca_cc_genes
## --------------------------------------------------------------------------
pca_tables <- function(prefix, pca, description, call, ...) {
    write_case(paste0(prefix, "_scores"), mat_df(pca), paste(description, "PC scores."), call, ...)
    write_case(paste0(prefix, "_rotation"), mat_df(attr(pca, "rotation"), id = "gene"),
               paste(description, "Rotation matrix."), call)
    write_case(paste0(prefix, "_variance"),
               data.frame(pc = colnames(pca), varExplained = attr(pca, "varExplained"),
                          percentVar = attr(pca, "percentVar")),
               paste(description, "Variance explained."), call)
}

# NOTE on reproducibility of the R result. run_pca_cc_genes calls
# scater::runPCA with its default BSPARAM = BiocSingular::bsparam(), which in
# current Bioconductor releases is FastAutoParam(), i.e. the *approximate*,
# randomly initialised IRLBA solver for an ordinary in-memory matrix. The R
# output therefore depends on the RNG seed and is only accurate to the IRLBA
# tolerance (about 1e-5 for trailing components, round-off for the leading
# ones). We fix the seed as the tricycle vignette does (set.seed(100)) and
# additionally record the same PCA computed with the exact solver
# (ExactParam), which is what pycycle implements.
pca_seed <- 100

# scater::runPCA exactly as called inside run_pca_cc_genes, on a fixed gene
# subset; this does not depend on any annotation package.
direct_idx <- seq_len(800)
set.seed(pca_seed)
direct <- runPCA(neurosphere_example[direct_idx, ], exprs_values = "logcounts", name = "PCA",
                 ntop = 500, ncomponents = 20)
pca_tables("pca_direct", reducedDim(direct, "PCA"),
           "scater::runPCA on the first 800 genes (ntop = 500, ncomponents = 20), default solver.",
           "set.seed(100); scater::runPCA(neurosphere_example[1:800, ], exprs_values = 'logcounts', ntop = 500, ncomponents = 20)",
           solver = class(BiocSingular::bsparam())[1], seed = pca_seed)
direct_exact <- runPCA(neurosphere_example[direct_idx, ], exprs_values = "logcounts", name = "PCA",
                       ntop = 500, ncomponents = 20, BSPARAM = BiocSingular::ExactParam())
pca_tables("pca_direct_exact", reducedDim(direct_exact, "PCA"),
           "scater::runPCA on the first 800 genes (ntop = 500, ncomponents = 20), exact SVD.",
           "scater::runPCA(neurosphere_example[1:800, ], exprs_values = 'logcounts', ntop = 500, ncomponents = 20, BSPARAM = BiocSingular::ExactParam())",
           solver = "ExactParam")

if (has_mm) {
    set.seed(pca_seed)
    gocc <- quiet(run_pca_cc_genes(neurosphere_example, exprs_values = "logcounts",
                                   species = "mouse"))
    pca <- reducedDim(gocc, "PCA")
    pca_tables("pca_cc_genes", pca, "run_pca_cc_genes with default arguments.",
               "run_pca_cc_genes(neurosphere_example, exprs_values = 'logcounts', species = 'mouse')",
               n_go_genes_found = nrow(gocc), solver = class(BiocSingular::bsparam())[1],
               seed = pca_seed)
    write_case("pca_cc_genes_subset", data.frame(gene = rownames(gocc)),
               "Genes retained by run_pca_cc_genes (GO:0007049 genes present in the data).",
               "rownames(run_pca_cc_genes(neurosphere_example))")
    new.ref <- attr(pca, "rotation")[, seq_len(2)]
    new_sce <- quiet(estimate_cycle_position(neurosphere_example, ref.m = new.ref,
                                             dimred = "tricycleEmbedding2"))
    write_case("position_new_reference",
               data.frame(cell = cells, tricyclePosition = new_sce$tricyclePosition),
               "Positions inferred with the reference re-learned by run_pca_cc_genes.",
               "estimate_cycle_position(neurosphere_example, ref.m = new.ref)",
               circular_correlation = num(as.numeric(cor.circular(circular(theta),
                                                    circular(new_sce$tricyclePosition)))))

    set.seed(pca_seed)
    gocc_sym <- quiet(run_pca_cc_genes(neurosphere_example, gname = symbols,
                                       gname.type = "SYMBOL", ntop = 200, ncomponents = 5))
    pca_tables("pca_cc_genes_symbol", reducedDim(gocc_sym, "PCA"),
               "run_pca_cc_genes with gene symbols, ntop = 200, ncomponents = 5.",
               "run_pca_cc_genes(neurosphere_example, gname = Gene, gname.type = 'SYMBOL', ntop = 200, ncomponents = 5)",
               n_go_genes_found = nrow(gocc_sym), solver = class(BiocSingular::bsparam())[1],
               seed = pca_seed)
} else {
    skip_case("pca_cc_genes", "org.Mm.eg.db is not installed")
}

## --------------------------------------------------------------------------
## G. plot_ccposition_den (density values behind the plot)
## --------------------------------------------------------------------------
den_tables <- function(name, p, description, call) {
    strati <- p$data
    overall <- p$layers[[2]]$data
    write_case(paste0(name, "_stratified"),
               data.frame(x = strati$x, y = strati$y, color = as.character(strati$color)),
               paste(description, "Stratified densities (strati.df)."), call)
    write_case(paste0(name, "_overall"), data.frame(x = overall$x, y = overall$y),
               paste(description, "Marginal density of all cells (all.df)."), call)
}
den_tables("density_sample_bw30",
           plot_ccposition_den(theta, sce$sample, "sample"),
           "plot_ccposition_den by sample, bw = 30.",
           "plot_ccposition_den(theta, sample, 'sample')")
den_tables("density_sample_bw10_weighted",
           plot_ccposition_den(theta, sce$sample, "sample", bw = 10, weighted = TRUE),
           "plot_ccposition_den by sample, bw = 10, weighted.",
           "plot_ccposition_den(theta, sample, 'sample', bw = 10, weighted = TRUE)")
den_tables("density_stage_bw10",
           quiet(plot_ccposition_den(theta, stage_sym, "CCStage", bw = 10, type = "circular")),
           "plot_ccposition_den by Schwabe stage (contains NA), bw = 10.",
           "plot_ccposition_den(theta, CCStage, 'CCStage', bw = 10, type = 'circular')")

## --------------------------------------------------------------------------
## H. cyclic colour scale and circular correlation
## --------------------------------------------------------------------------
hue.colors <- c("#2E22EA", "#9E3DFB", "#F86BE2", "#FCCE7B", "#C4E416", "#4BBA0F", "#447D87", "#2C24E9")
write_case("cyclic_palette",
           data.frame(theta = seq(from = 0, to = 2 * pi, length.out = 500),
                      color = grDevices::colorRampPalette(hue.colors)(500)),
           "The 500-colour cyclic palette of circle_scale_legend.",
           "colorRampPalette(hue.colors)(500)")
alt.colors <- c("#000000", "#FF8800", "#13579B", "#FFFFFF", "#010203")
write_case("cyclic_palette_alt",
           data.frame(theta = seq(from = 0, to = 2 * pi, length.out = 97),
                      color = grDevices::colorRampPalette(alt.colors)(97)),
           "A 97-colour ramp through five arbitrary anchors.",
           "colorRampPalette(c('#000000', '#FF8800', '#13579B', '#FFFFFF', '#010203'))(97)")

write_case("circular_correlation",
           data.frame(cell = cells, x = theta, y = theta_centered),
           "Inputs for the circular correlation coefficient.",
           "circular::cor.circular(circular(x), circular(y))",
           value = num(as.numeric(cor.circular(circular(theta), circular(theta_centered)))))

## --------------------------------------------------------------------------
## manifest
## --------------------------------------------------------------------------
pkg_version <- function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else NA_character_
}
pkgs <- c("tricycle", "SingleCellExperiment", "SummarizedExperiment", "scater", "BiocSingular",
          "circular", "Matrix", "AnnotationDbi", "org.Mm.eg.db", "org.Hs.eg.db")
manifest <- list(
    description = paste("Reference output of the R/Bioconductor package tricycle on its",
                        "neurosphere_example dataset. Generated by",
                        "tools/r_reference/generate_reference.R; do not edit by hand."),
    r_version = R.version.string,
    platform = R.version$platform,
    blas = tryCatch(basename(extSoftVersion()[["BLAS"]]), error = function(e) NA_character_),
    lapack = tryCatch(basename(La_library()), error = function(e) NA_character_),
    packages = as.list(setNames(vapply(pkgs, pkg_version, character(1)), pkgs)),
    number_format = "%.17g",
    cases = cases,
    skipped = skipped
)
write_json(manifest, file.path(out_dir, "manifest.json"), pretty = TRUE, auto_unbox = TRUE,
           na = "null", null = "null")
message(sprintf("Wrote %d reference tables (%d skipped) to %s",
                length(cases), length(skipped), normalizePath(out_dir)))
