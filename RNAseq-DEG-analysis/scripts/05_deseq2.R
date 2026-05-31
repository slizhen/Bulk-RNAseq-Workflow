
library(DESeq2)
library(tximport)

setwd()

txi <- readRDS("txi_salmon.rds")

colData <- read.table("command/coldata.tsv", 
                      header = TRUE, row.names = 1, sep = "\t")

stopifnot(is.data.frame(colData))

colData$condition <- factor(colData$condition, levels = c("control", "dex"))

stopifnot(all(colnames(txi$counts) %in% rownames(colData)))


colData <- colData[colnames(txi$counts), , drop = FALSE]

stopifnot(all(colnames(txi$counts) == rownames(colData)))


dds <- DESeqDataSetFromTximport(txi, colData, design = ~ condition)


group_min <- min(table(colData$condition))
keep <- rowSums(counts(dds) >= 10) >= min(table(colData$condition))

dds <- dds[keep, ]

dds <- DESeq(dds)

dir.create("results", showWarnings = FALSE)
saveRDS(dds, "results/dds.rds")


