#!/usr/bin/env Rscript
# Export the annotation snapshots bundled with pycycle.
#
# The R package tricycle queries org.Mm.eg.db / org.Hs.eg.db at run time in
# three places. This script evaluates exactly those queries once and stores
# the answers, so that pycycle can reproduce the R behaviour without
# Bioconductor:
#
#   go_cell_cycle_<species>.csv   run_pca_cc_genes:
#       AnnotationDbi::select(db, keytype = "GOALL", keys = "GO:0007049",
#                             columns = <ENSEMBL | SYMBOL>)
#   ensembl_symbol_<species>.csv  project_cycle_space / estimate_Schwabe_stage:
#       AnnotationDbi::mapIds(db, keys, column = "SYMBOL", keytype = "ENSEMBL",
#                             multiVals = "first")
#
# The Ensembl -> symbol table is restricted to genes whose (upper-cased) symbol
# occurs in the neuroRef reference or in RevelioGeneList. Genes outside that
# set can never be matched by either function, so the restriction cannot alter
# a result; it keeps the files small.
#
# Usage (from the repository root):
#   Rscript tools/r_reference/export_annotation.R [output-dir]
#   python tools/r_reference/build_package_data.py --manifest-only

suppressPackageStartupMessages({
    library(tricycle)
    library(AnnotationDbi)
    library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[[1]] else
    file.path("src", "pycycle", "datasets", "data", "annotation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

data_env <- new.env(parent = emptyenv())
data("neuroRef", package = "tricycle", envir = data_env)
data("RevelioGeneList", package = "tricycle", envir = data_env)
neuroRef <- data_env[["neuroRef"]]
RevelioGeneList <- data_env[["RevelioGeneList"]]
wanted <- unique(toupper(c(neuroRef$SYMBOL, neuroRef$symbol, unlist(RevelioGeneList))))

write_csv <- function(df, file) {
    df[is.na(df)] <- ""
    write.table(df, file = file.path(out_dir, file), sep = ",", quote = TRUE,
                row.names = FALSE, col.names = TRUE, na = "", fileEncoding = "UTF-8")
    message(sprintf("%-28s %6d rows", file, nrow(df)))
}

dbs <- list(mouse = "org.Mm.eg.db", human = "org.Hs.eg.db")
provenance <- list()

for (species in names(dbs)) {
    pkg <- dbs[[species]]
    db <- getExportedValue(pkg, pkg)

    # --- GO:0007049 and descendants, as queried by run_pca_cc_genes ---------
    ens <- suppressMessages(AnnotationDbi::select(
        db, keytype = "GOALL", keys = "GO:0007049", columns = "ENSEMBL"))[, "ENSEMBL"]
    sym <- suppressMessages(AnnotationDbi::select(
        db, keytype = "GOALL", keys = "GO:0007049", columns = "SYMBOL"))[, "SYMBOL"]
    ens <- unique(ens[!is.na(ens)])
    sym <- unique(sym[!is.na(sym)])
    # Long format: the two identifier types are queried independently and only
    # membership is ever used (R: `gname %in% cycle.anno`), so the Ensembl IDs
    # and the symbols are not paired with one another.
    write_csv(data.frame(type = rep(c("ENSEMBL", "SYMBOL"), c(length(ens), length(sym))),
                         gene = c(ens, sym), stringsAsFactors = FALSE),
              sprintf("go_cell_cycle_%s.csv", species))

    # --- Ensembl -> symbol, multiVals = "first" -----------------------------
    keys <- AnnotationDbi::keys(db, keytype = "ENSEMBL")
    symbol <- suppressMessages(AnnotationDbi::mapIds(
        db, keys = keys, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
    map <- data.frame(ENSEMBL = keys, SYMBOL = unname(symbol), stringsAsFactors = FALSE)
    map <- map[!is.na(map$SYMBOL) & toupper(map$SYMBOL) %in% wanted, ]
    map <- map[order(map$ENSEMBL), ]
    write_csv(map, sprintf("ensembl_symbol_%s.csv", species))

    meta <- AnnotationDbi::metadata(db)
    pick <- function(name) {
        v <- meta$value[meta$name == name]
        if (length(v)) v[[1]] else NA_character_
    }
    provenance[[species]] <- list(
        package = pkg,
        version = as.character(packageVersion(pkg)),
        go_source_date = pick("GOSOURCEDATE"),
        ensembl_source_date = pick("ENSOURCEDATE"),
        entrez_source_date = pick("EGSOURCEDATE"),
        n_go_cell_cycle_ensembl = length(ens),
        n_go_cell_cycle_symbol = length(sym),
        n_ensembl_symbol = nrow(map)
    )
}

provenance$go_term <- "GO:0007049"
provenance$tricycle_version <- as.character(packageVersion("tricycle"))
provenance$AnnotationDbi_version <- as.character(packageVersion("AnnotationDbi"))
write_json(provenance, file.path(out_dir, "provenance.json"), pretty = TRUE,
           auto_unbox = TRUE, na = "null")
message("Annotation snapshots written to ", normalizePath(out_dir))
