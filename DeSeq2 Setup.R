#make sure that you have DeSeq2 library installed, otherwise run following commandss:
#install.packages("BiocManager")
#BiocManager::install("DESeq2")

setwd('~') #Dont forget to change your working directory!!!
library(DESeq2)

counts_data <- read.delim("prepared_datasets/deseq2_ready/deseq2_counts.tsv", row.names = "gene_id", check.names = FALSE)
sample_info <- read.csv("prepared_datasets/deseq2_ready/deseq2_coldata.csv", row.names = "sample_key", check.names = FALSE)

sample_info$sample_type <- relevel(factor(sample_info$sample_type), ref = "Solid Tissue Normal")
sample_info$cohort <- factor(sample_info$cohort)

dds <- DESeqDataSetFromMatrix(countData = counts_data, colData = sample_info, design = ~ cohort + sample_type)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("sample_type", "Primary Tumor", "Solid Tissue Normal"))
write.csv(res, "prepared_datasets/deseq2_ready/deseq_results.csv")
 