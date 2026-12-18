# Fragment size distributions from deeptools bamPEFragmentSize --outRawFragmentLengths
source(file.path(snakemake@scriptdir, "common.R"))

files <- name_by_sample(snakemake@input$txts, ".fragSizes.txt")
frag <- rbindlist(
    lapply(files, function(f) fread(f, skip = "Size", select = c("Size", "Occurrences"))),
    idcol = "Sample"
)
frag[, Label := short_name(Sample)]
write_tsv(frag, snakemake@output$tsv)

plt(
    Occurrences ~ Size,
    data = frag,
    facet = ~Label,
    type = "l",
    lwd = 0.5,
    xlim = c(0, 500),
    facet.args = list(free = TRUE),
    main = "Fragment Size Distributions",
    xlab = "Fragment size (bp)",
    ylab = "Frequency",
    theme = QC_THEME,
    file = snakemake@output$pdf,
    width = 9,
    height = 6
)
