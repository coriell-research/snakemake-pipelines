# Genomic annotation of Genrich peaks with ChIPseeker
source(file.path(snakemake@scriptdir, "common.R"))
suppressPackageStartupMessages(library(ChIPseeker))
suppressPackageStartupMessages(library(AnnotationDbi))

txdb <- loadDb(snakemake@input$txdb)

files <- name_by_sample(snakemake@input$peaks, ".narrowPeak")
peaks <- lapply(files, readPeakFile)

anno <- lapply(
    peaks,
    annotatePeak,
    TxDb = txdb,
    tssRegion = unlist(snakemake@params$tss_region),
    verbose = FALSE
)

anno_stats <- rbindlist(
    lapply(anno, function(x) as.data.table(x@annoStat)),
    idcol = "Sample"
)
anno_stats[, Feature := as.character(Feature)]
# consistent feature order across samples: ChIPseeker's order of first appearance
anno_stats[, Feature := factor(Feature, levels = unique(Feature))]
anno_stats[, Label := short_name(Sample)]
write_tsv(anno_stats, snakemake@output$tsv)

plt(
    Frequency ~ Sample | Feature,
    data = anno_stats,
    type = type_barplot(beside = FALSE, lighten = FALSE),
    xaxl = short_name,
    xaxr = 45,
    main = "Peak Annotation",
    xlab = "Sample",
    ylab = "Percentage of peaks (%)",
    palette = "Paired",
    legend = legend("right!", title = "Feature"),
    theme = QC_THEME,
    file = snakemake@output$pdf,
    width = 9,
    height = 6
)
