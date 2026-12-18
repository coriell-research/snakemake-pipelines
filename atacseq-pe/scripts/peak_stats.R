# Peak counts, peak width distributions and cross-sample peak overlaps
source(file.path(snakemake@scriptdir, "common.R"))
suppressPackageStartupMessages(library(ChIPseeker))
suppressPackageStartupMessages(library(GenomicRanges))
suppressPackageStartupMessages(library(ComplexHeatmap))

files <- name_by_sample(snakemake@input$peaks, ".narrowPeak")
peaks <- lapply(files, readPeakFile)

# --- Peak counts and size summaries -----------------------------------------
peak_stats <- rbindlist(
    lapply(peaks, function(x) {
        w <- width(x)
        data.table(
            N_peaks = length(x),
            Total_bp = sum(w),
            Median_width = median(w),
            Mean_width = mean(w),
            Min_width = min(w),
            Max_width = max(w)
        )
    }),
    idcol = "Sample"
)
peak_stats[, Label := short_name(Sample)]
write_tsv(peak_stats, snakemake@output$counts_tsv)

sample_barplot(
    N_peaks ~ Sample,
    data = peak_stats,
    file = snakemake@output$counts_pdf,
    main = "Number of Peaks",
    ylab = "Peaks"
)

# --- Peak widths ------------------------------------------------------------
peak_widths <- rbindlist(
    lapply(peaks, function(x) data.table(Width = width(x))),
    idcol = "Sample"
)
peak_widths[, Label := factor(short_name(Sample))]
write_tsv(peak_widths, snakemake@output$widths_tsv)

plt(
    Label ~ log10(Width),
    data = peak_widths,
    type = "ridge",
    main = "Peak Width Distributions",
    xaxb = 2:4,
    xaxl = function(x) format(10^x, big.mark = ",", scientific = FALSE),
    xlab = "Peak width (bp)",
    ylab = "Sample",
    theme = QC_THEME,
    file = snakemake@output$widths_pdf,
    width = 8,
    height = 6
)

# --- Overlaps: merge all peaks into consensus regions, score each sample ------
consensus <- reduce(unlist(GRangesList(lapply(unname(peaks), granges))))
peak_sets <- lapply(peaks, function(x) which(overlapsAny(consensus, x)))
names(peak_sets) <- short_name(names(peak_sets))
comb_mat <- make_comb_mat(peak_sets)

top <- head(order(comb_size(comb_mat), decreasing = TRUE), snakemake@params$max_combinations)
comb_mat <- comb_mat[top]

overlaps <- data.table(
    Combination = comb_name(comb_mat),
    Samples = vapply(
        comb_name(comb_mat),
        function(code) paste(set_name(comb_mat)[strsplit(code, "")[[1]] == "1"], collapse = ";"),
        character(1)
    ),
    Degree = comb_degree(comb_mat),
    Size = comb_size(comb_mat)
)
write_tsv(overlaps, snakemake@output$upset_tsv)

pdf(snakemake@output$upset_pdf, width = 9, height = 6)
draw(
    UpSet(
        comb_mat,
        comb_order = order(comb_size(comb_mat), decreasing = TRUE),
        top_annotation = upset_top_annotation(comb_mat, add_numbers = TRUE),
        right_annotation = upset_right_annotation(comb_mat, add_numbers = TRUE)
    )
)
invisible(dev.off())
