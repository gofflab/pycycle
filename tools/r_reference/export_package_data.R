#!/usr/bin/env Rscript
# Export the datasets shipped with Bioconductor tricycle to plain-text
# interchange files. These are converted into the files bundled with pycycle by
# tools/r_reference/build_package_data.py.
#
# Usage: Rscript tools/r_reference/export_package_data.R <output-dir>
#
# All floating-point values are written with 17 significant digits so that the
# IEEE-754 doubles round-trip exactly between R and Python.

suppressPackageStartupMessages({
    library(tricycle)
    library(SingleCellExperiment)
    library(Matrix)
    library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[[1]] else "tricycle_export"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

num <- function(x) sprintf("%.17g", x)

write_table <- function(df, file) {
    write.table(df, file = file.path(out_dir, file), sep = ",", quote = TRUE,
                row.names = FALSE, col.names = TRUE, qmethod = "double")
}

write_triplets <- function(m, file) {
    m <- as(as(m, "generalMatrix"), "TsparseMatrix")
    write_table(data.frame(gene = m@i, cell = m@j, value = num(m@x)), file)
}

## neuroRef -------------------------------------------------------------------
data(neuroRef, package = "tricycle")
write_table(data.frame(
    id = rownames(neuroRef),
    pc1.rot = num(neuroRef$pc1.rot),
    pc2.rot = num(neuroRef$pc2.rot),
    ensembl = neuroRef$ensembl,
    symbol = neuroRef$symbol,
    SYMBOL = neuroRef$SYMBOL
), "neuroRef.csv")

## RevelioGeneList ------------------------------------------------------------
data(RevelioGeneList, package = "tricycle")
write_json(lapply(RevelioGeneList, as.character),
           file.path(out_dir, "RevelioGeneList.json"), pretty = TRUE, auto_unbox = FALSE)

## neurosphere_example --------------------------------------------------------
data(neurosphere_example, package = "tricycle")
sce <- neurosphere_example
write_table(data.frame(
    cell = colnames(sce),
    TotalUMIs = num(sce$TotalUMIs),
    sample = sce$sample
), "neurosphere_example_obs.csv")
write_table(data.frame(
    gene_id = rownames(sce),
    Gene = rowData(sce)$Gene,
    Accession = rowData(sce)$Accession
), "neurosphere_example_var.csv")
write_triplets(assay(sce, "logcounts"), "neurosphere_example_logcounts.csv")
write_triplets(assay(sce, "counts"), "neurosphere_example_counts.csv")

## provenance -----------------------------------------------------------------
write_json(list(
    source = "Bioconductor tricycle",
    tricycle_version = as.character(packageVersion("tricycle")),
    r_version = R.version.string,
    exported = format(Sys.Date())
), file.path(out_dir, "provenance.json"), pretty = TRUE, auto_unbox = TRUE)

message("Exported tricycle package data to ", normalizePath(out_dir))
