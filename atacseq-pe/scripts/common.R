# Shared helpers for the QC scripts. Sourced by each script run via Snakemake's `script:` directive.

if (exists("snakemake") && length(snakemake@log) > 0) {
    .qc_log <- file(snakemake@log[[1]], open = "wt")
    sink(.qc_log, type = "message")
    sink(.qc_log, type = "output")
}

suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(tinyplot))

# tinyplot themes are passed per call: a tpar() theme is lost when `file =` opens a new device
QC_THEME <- "broadsheet"

#' Display label: drop the Illumina sample-sheet suffix (e.g. "_S13")
short_name <- function(x) gsub("_S[0-9]+$", "", x)

#' Sample ID from a file path by stripping a known suffix from the basename
sample_from_path <- function(path, suffix) {
    b <- basename(path)
    stopifnot(all(endsWith(b, suffix)))
    substr(b, 1, nchar(b) - nchar(suffix))
}

#' Name a vector of paths by sample ID
name_by_sample <- function(paths, suffix) {
    paths <- unlist(paths)
    setNames(paths, sample_from_path(paths, suffix))
}

write_tsv <- function(dt, path) fwrite(dt, path, sep = "\t")

#' Read featureCounts .summary files. Duplicates are ignored by featureCounts
#' (--ignoreDup), so they are dropped from the denominator.
read_fc_summary <- function(files, suffix) {
    files <- name_by_sample(files, suffix)
    fc <- rbindlist(
        lapply(files, function(x) setnames(fread(x), c("Status", "Count"))),
        idcol = "Sample"
    )
    fc[
        Status != "Unassigned_Duplicate",
        .(Assigned_reads = Count[Status == "Assigned"], Total_reads = sum(Count)),
        by = Sample
    ]
}

#' Standard per-sample barplot
sample_barplot <- function(formula, data, file, main, ylab, ...) {
    plt(
        formula,
        data = data,
        type = "bar",
        xaxl = short_name,
        xaxr = 45,
        main = main,
        xlab = "Sample",
        ylab = ylab,
        theme = QC_THEME,
        file = file,
        width = 8,
        height = 6,
        ...
    )
}
