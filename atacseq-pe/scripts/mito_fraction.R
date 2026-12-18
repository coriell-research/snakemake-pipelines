# Fraction of mapped reads on chrM (computed in the bowtie2 rule)
source(file.path(snakemake@scriptdir, "common.R"))

mt <- rbindlist(lapply(unlist(snakemake@input$tsvs), fread, skip = "Sample"))
mt[, Label := short_name(Sample)]
write_tsv(mt, snakemake@output$tsv)

sample_barplot(
    chrM_fraction ~ Sample,
    data = mt,
    file = snakemake@output$pdf,
    main = "Mitochondrial Fraction",
    ylab = "Proportion MT Reads",
    xord = "asc"
)
