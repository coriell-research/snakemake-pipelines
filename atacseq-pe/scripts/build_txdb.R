# Build and cache a TxDb from the GENCODE GTF for ChIPseeker peak annotation
source(file.path(snakemake@scriptdir, "common.R"))
suppressPackageStartupMessages(library(txdbmaker))
suppressPackageStartupMessages(library(AnnotationDbi))

txdb <- makeTxDbFromGFF(snakemake@input$gtf, format = "gtf")
saveDb(txdb, snakemake@output$txdb)
