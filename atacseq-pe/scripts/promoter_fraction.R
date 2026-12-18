# Fraction of (non-duplicate) reads in promoter windows, from featureCounts summaries
source(file.path(snakemake@scriptdir, "common.R"))

frip <- read_fc_summary(snakemake@input$summaries, ".featurecounts.txt.summary")
frip[, FRiP := Assigned_reads / Total_reads]
frip[, Label := short_name(Sample)]
write_tsv(frip, snakemake@output$tsv)

sample_barplot(
    FRiP ~ Sample,
    data = frip,
    file = snakemake@output$pdf,
    main = "Fraction of Reads in Promoters",
    ylab = "Proportion of Reads in Promoters",
    xord = "asc"
)
