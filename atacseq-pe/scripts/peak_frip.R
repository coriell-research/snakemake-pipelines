# Fraction of (non-duplicate) reads in each sample's own Genrich peaks
source(file.path(snakemake@scriptdir, "common.R"))

thr <- snakemake@params$thresholds

frip <- read_fc_summary(snakemake@input$summaries, ".peaks.featurecounts.txt.summary")
frip[, FRiP := Assigned_reads / Total_reads]
frip[, Label := short_name(Sample)]
write_tsv(frip, snakemake@output$tsv)

sample_barplot(
    FRiP ~ Sample,
    data = frip,
    file = snakemake@output$pdf,
    main = sprintf("Fraction of Reads in Peaks (dashed: %s acceptable, %s ideal)", thr$warn, thr$pass),
    ylab = "FRiP",
    xord = "asc",
    ylim = c(0, max(c(frip$FRiP, thr$pass)) * 1.05),
    draw = abline(h = c(thr$warn, thr$pass), lty = 2, col = c("orange", "darkgreen"))
)
