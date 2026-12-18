# TSS enrichment profiles and scores from deeptools computeMatrix reference-point output.
# Profiles are normalized to the mean of the outer bins of each flank (ENCODE-style);
# the TSS enrichment score is the max of the normalized profile.
source(file.path(snakemake@scriptdir, "common.R"))

upstream <- snakemake@params$upstream
downstream <- snakemake@params$downstream
bin_size <- snakemake@params$bin_size
bg_bins <- snakemake@params$bg_bins

read_tss_profile <- function(f) {
    mat <- as.matrix(fread(cmd = paste("zcat", shQuote(f)), skip = 1, drop = 1:6))
    stopifnot(ncol(mat) == (upstream + downstream) / bin_size)
    data.table(
        Position = seq(-upstream, downstream - bin_size, by = bin_size) + bin_size / 2,
        Signal = colMeans(mat, na.rm = TRUE)
    )
}

files <- name_by_sample(snakemake@input$mats, ".tss.mat.gz")
profiles <- rbindlist(lapply(files, read_tss_profile), idcol = "Sample")

bg_cutoff <- min(upstream, downstream) - bg_bins * bin_size
profiles[, Background := mean(Signal[abs(Position) > bg_cutoff]), by = Sample]
profiles[, Enrichment := Signal / Background]
profiles[, Label := short_name(Sample)]

scores <- profiles[, .(TSS_enrichment = max(Enrichment)), by = .(Sample, Label)]

write_tsv(profiles, snakemake@output$profiles_tsv)
write_tsv(scores, snakemake@output$scores_tsv)

plt(
    Enrichment ~ Position | Label,
    data = profiles,
    type = "l",
    lwd = 2,
    main = "TSS Enrichment",
    xlab = "Distance from TSS (bp)",
    ylab = "Normalized signal",
    legend = legend("bottom!", title = "Sample", bty = "o", ncol = 2),
    theme = QC_THEME,
    file = snakemake@output$profiles_pdf,
    width = 8,
    height = 6
)

sample_barplot(
    TSS_enrichment ~ Sample,
    data = scores,
    file = snakemake@output$scores_pdf,
    main = "TSS Enrichment Score",
    ylab = "TSS enrichment",
    xord = "asc"
)
