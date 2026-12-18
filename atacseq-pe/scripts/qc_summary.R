# Per-sample QC summary: join metrics from the other QC rules and flag them against thresholds
source(file.path(snakemake@scriptdir, "common.R"))
suppressPackageStartupMessages(library(ComplexHeatmap))

samples <- unlist(snakemake@params$samples)
thresholds <- snakemake@params$thresholds

read_metric <- function(path, cols) {
    dt <- fread(path, select = c("Sample", names(cols)))
    setnames(dt, names(cols), unname(cols))
    dt
}

# samtools markdup stats: duplication rate and estimated library size
parse_markdup <- function(f) {
    x <- fread(f, sep = ":", header = FALSE, col.names = c("Key", "Value"), fill = TRUE, skip = "READ:")
    v <- setNames(as.numeric(trimws(x$Value)), trimws(x$Key))
    data.table(
        Dup_rate = v[["DUPLICATE PAIR"]] / v[["PAIRED"]],
        Est_library_size = v[["ESTIMATED_LIBRARY_SIZE"]]
    )
}
markdup <- rbindlist(
    lapply(name_by_sample(snakemake@input$markdup, ".stats.txt"), parse_markdup),
    idcol = "Sample"
)

# deeptools plotFingerprint quality metrics (labels are the Snakefile sample IDs)
fp <- fread(snakemake@input$fingerprint, check.names = FALSE)
fingerprint <- data.table(
    Sample = fp[["Sample"]],
    Fingerprint_AUC = fp[["AUC"]],
    Fingerprint_elbow = fp[["Elbow Point"]],
    Synthetic_JSD = if ("Synthetic JS Distance" %in% names(fp)) fp[["Synthetic JS Distance"]] else NA_real_
)

tables <- list(
    read_metric(snakemake@input$mito, c(chrM_fraction = "chrM_fraction")),
    read_metric(snakemake@input$tss, c(TSS_enrichment = "TSS_enrichment")),
    read_metric(snakemake@input$frip, c(FRiP = "FRiP_peaks")),
    read_metric(snakemake@input$promoter, c(FRiP = "FRiP_promoters")),
    read_metric(snakemake@input$peaks, c(N_peaks = "N_peaks")),
    read_metric(snakemake@input$banding, c(NFR_mono_ratio = "NFR_mono_ratio", Mono_present = "Mono_present")),
    markdup,
    fingerprint
)
for (t in tables) {
    missing <- setdiff(samples, t$Sample)
    if (length(missing)) stop("QC table is missing samples: ", paste(missing, collapse = ", "))
}
summary_dt <- Reduce(function(a, b) merge(a, b, by = "Sample", all = TRUE), tables)
summary_dt <- summary_dt[match(samples, Sample)]
summary_dt[, Label := short_name(Sample)]

# metric column -> threshold key in config qc_thresholds
threshold_keys <- c(
    chrM_fraction = "chrM_fraction",
    TSS_enrichment = "tss_enrichment",
    FRiP_peaks = "frip_peaks",
    N_peaks = "n_peaks",
    Dup_rate = "dup_rate",
    NFR_mono_ratio = "nfr_mono_ratio"
)

grade <- function(x, thr) {
    if (is.null(thr)) return(rep(NA_character_, length(x)))
    if (thr$pass >= thr$warn) {  # higher is better
        fifelse(x >= thr$pass, "PASS", fifelse(x >= thr$warn, "WARN", "FAIL"))
    } else {                     # lower is better
        fifelse(x <= thr$pass, "PASS", fifelse(x <= thr$warn, "WARN", "FAIL"))
    }
}
for (m in names(threshold_keys)) {
    summary_dt[, (paste0(m, "_status")) := grade(get(m), thresholds[[threshold_keys[[m]]]])]
}
summary_dt[, Mono_present_status := fifelse(Mono_present, "PASS", "FAIL")]

setcolorder(summary_dt, c("Sample", "Label"))
write_tsv(summary_dt, snakemake@output$tsv)

# --- Heat-table ---------------------------------------------------------------
metrics <- c(
    "chrM_fraction", "TSS_enrichment", "FRiP_peaks", "FRiP_promoters", "N_peaks",
    "Dup_rate", "Est_library_size", "NFR_mono_ratio", "Mono_present",
    "Fingerprint_AUC", "Fingerprint_elbow", "Synthetic_JSD"
)
fmt <- function(m, x) {
    if (is.logical(x)) return(ifelse(x, "yes", "no"))
    switch(
        m,
        N_peaks = , Est_library_size = format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE),
        formatC(x, format = "f", digits = 3)
    )
}

status_mat <- sapply(metrics, function(m) {
    s <- paste0(m, "_status")
    if (s %in% names(summary_dt)) summary_dt[[s]] else rep("NONE", nrow(summary_dt))
})
status_mat[is.na(status_mat)] <- "NONE"
value_mat <- sapply(metrics, function(m) fmt(m, summary_dt[[m]]))
rownames(status_mat) <- rownames(value_mat) <- summary_dt$Label
status_mat <- matrix(status_mat, nrow = nrow(summary_dt), dimnames = list(summary_dt$Label, metrics))
value_mat <- matrix(value_mat, nrow = nrow(summary_dt), dimnames = list(summary_dt$Label, metrics))

status_cols <- c(PASS = "#7fc97f", WARN = "#fdc086", FAIL = "#f0027f", NONE = "grey90")

ht <- Heatmap(
    status_mat,
    name = "Status",
    col = status_cols,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_names_side = "left",
    column_names_rot = 45,
    rect_gp = gpar(col = "white", lwd = 2),
    column_title = "ATAC-seq QC Summary",
    heatmap_legend_param = list(
        at = names(status_cols),
        labels = c("Pass", "Warn", "Fail", "No threshold")
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
        grid.text(value_mat[i, j], x, y, gp = gpar(fontsize = 9))
    }
)

pdf(snakemake@output$pdf, width = 11, height = 2 + 0.5 * nrow(status_mat))
draw(ht, heatmap_legend_side = "right")
invisible(dev.off())
