# Nucleosome banding metrics from fragment size histograms (ENCODE ATAC bands)
source(file.path(snakemake@scriptdir, "common.R"))

files <- name_by_sample(snakemake@input$txts, ".fragSizes.txt")
frag <- rbindlist(
    lapply(files, function(f) fread(f, skip = "Size", select = c("Size", "Occurrences"))),
    idcol = "Sample"
)

bands <- list(
    NFR = unlist(snakemake@params$nfr),
    Mono = unlist(snakemake@params$mono),
    Di = unlist(snakemake@params$di)
)
in_band <- function(size, b) size >= b[1] & size <= b[2]

banding <- frag[, {
    total <- sum(Occurrences)
    fr <- lapply(bands, function(b) sum(Occurrences[in_band(Size, b)]) / total)
    max_size <- max(Size)
    # fraction expected in the mono band if fragments were spread evenly over all sizes
    mono_expected <- (diff(bands$Mono) + 1) / max_size
    .(
        Total_fragments = total,
        NFR = fr$NFR,
        Mono = fr$Mono,
        Di = fr$Di,
        Other = 1 - fr$NFR - fr$Mono - fr$Di,
        NFR_mono_ratio = fr$NFR / fr$Mono,
        Mono_present = fr$Mono > mono_expected
    )
}, by = Sample]
banding[, Label := short_name(Sample)]
write_tsv(banding, snakemake@output$tsv)

long <- melt(
    banding,
    id.vars = c("Sample", "Label"),
    measure.vars = c("NFR", "Mono", "Di", "Other"),
    variable.name = "Band",
    value.name = "Fraction"
)

plt(
    Fraction ~ Sample | Band,
    data = long,
    type = type_barplot(beside = FALSE, lighten = FALSE),
    xaxl = short_name,
    xaxr = 45,
    main = "Nucleosome Banding",
    xlab = "Sample",
    ylab = "Fraction of fragments",
    palette = "Dark 2",
    legend = legend("right!", title = "Band"),
    theme = QC_THEME,
    file = snakemake@output$pdf,
    width = 9,
    height = 6
)
