# Load all the required libraries
library(GEOquery)
library(tidyverse)
library(limma)
library(R.utils)
library(illuminaHumanv4.db)
library(hgug4110b.db)
library(biomaRt)

# Process GSE43795 data set
# Get metadata and feature data
gse43795 <- getGEO("GSE43795", GSEMatrix = TRUE)

gse43795_eset <- lapply(gse43795, function(x) {
  if (is(x, "SummarizedExperiment")) {
    as(x, "ExpressionSet")
  } else {
    x
  }
})

gse43795_metadata <- pData(gse43795_eset[[1]]) %>%
    as_tibble(rownames = "Sample_ID") %>%
    filter(source_name_ch1 %in% c("solid-pseudopapillary neoplasm", "non-neoplastic pancreas"))

# GSM1071369 is titled SPN-14, but the metadata says ductal carcinoma

gse43795_feature_data <- fData(gse43795_eset[[1]]) %>%
    as_tibble(rownames = "ID_REF") %>%
    dplyr::select(ID, Entrez_Gene_ID, Symbol)

# Download all supplementary files for the series (includes the .tar raw file)
getGEOSuppFiles("GSE43795")

# Set the file path
tarfile <- "GSE43795/GSE43795_RAW.tar"

# Unpack the tar file into a subfolder
untar(tarfile, exdir = "GSE43795/raw_data")

# Gunzip them if they are compressed
txt_files <- list.files("GSE43795/raw_data", pattern = "\\.gz$", full.names = TRUE)
sapply(txt_files, R.utils::gunzip, overwrite=TRUE)

raw_files <- list.files("GSE43795/raw_data", pattern = "\\.txt$", full.names = TRUE)

# Path to the file
gzfile <- "GSE43795/GSE43795_non_normalized.txt.gz"

# Unzip into the same folder
gunzip(gzfile, overwrite = TRUE)

# Read the non-normalized TXT file
data <- read.delim("GSE43795/GSE43795_non_normalized.txt", stringsAsFactors = FALSE)

# Expression columns: S.*, A.*, E.*, N.*
expr_cols <- grep("^[SANE]\\.", colnames(data))

# Detection P-values: Detection.Pval.*
det_cols <- grep("^Detection.Pval", colnames(data))

# Create expression and detection matrices
exprs_mat <- as.matrix(data[, expr_cols])
detP_mat <- as.matrix(data[, det_cols])
rownames(exprs_mat) <- data$ID_REF
rownames(detP_mat) <- data$ID_REF
colnames(detP_mat) <- colnames(exprs_mat)

# Perform log2 transformation, background correction, quantile normalization 
exprs_mat <- neqc(x = exprs_mat, detection.p = detP_mat)

# Only keep the samples we care about
cols_to_keep <- c(paste0("S.", 1:13), paste0("N.", 1:5))
exprs_mat <- exprs_mat[, cols_to_keep]
detP_mat <- detP_mat[, cols_to_keep]

# Exclude expression rows where all detection p-values are < 0.05
expressed <- apply(detP_mat < 0.05, 1, any)
exprs_mat <- exprs_mat[expressed,]

# Helper function that retrieves annotations from the annotation package.
getRefInfo <- function(annotationPackagePrefix, suffix, secondColumnName=NULL) {
    info <- get(paste0(annotationPackagePrefix, suffix))
    info <- info[mappedkeys(info)] # Returns the subset of mapped keys.
    
    df <- as.data.frame(info)
    
    if (!is.null(secondColumnName)) {
        colnames(df) <- c("Illumina_ID", secondColumnName)
    }
    
    return(df)
}

# We are working with Illumina microarray data.
annotationPackagePrefix <- "illuminaHumanv4"

# Retrieve annotations regarding probe quality.
probeQualityRef <- getRefInfo(annotationPackagePrefix, "PROBEQUALITY")
# Retrieve annotations regarding probe reporter type (what type of control, etc.)
probeReporterRef <- getRefInfo(annotationPackagePrefix, "REPORTERGROUPNAME", "Probe_Reporter_Type")

# Identify control probes
controlProbes <- probeReporterRef$Illumina_ID[which(probeReporterRef$Probe_Reporter_Type == "negative")]
controlProbes <- intersect(controlProbes, rownames(exprs_mat))

# Keep probes that are perfect or good
perfectProbes <- probeQualityRef$IlluminaID[which(grepl("Perfect", probeQualityRef$ProbeQuality))]
goodProbes <- probeQualityRef$IlluminaID[which(grepl("Good", probeQualityRef$ProbeQuality))]
effectiveProbes <- c(perfectProbes, goodProbes)

# Identify which perfect/good probes are not control probes.
signalExprProbes <- intersect(rownames(exprs_mat), effectiveProbes)
signalExprProbes <- setdiff(signalExprProbes, controlProbes)

# Retrieve the data for the probes we want to analyze.
exprs_mat <- exprs_mat[signalExprProbes,]
detP_mat <- detP_mat[signalExprProbes,]

# Retrieve annotations for gene identifiers.
probeEntrezRef <- getRefInfo(annotationPackagePrefix, "ENTREZID")

# Map Entrez IDs to expression matrix
entrez_ids <- probeEntrezRef$gene_id[
    match(rownames(exprs_mat), probeEntrezRef$probe_id)
]

# Map Entrez IDs to expression matrix, and keep illumina probes when there's no Entrez genes annotated
rownames(exprs_mat) <- ifelse(
    is.na(entrez_ids),
    rownames(exprs_mat),
    entrez_ids
)

# Average duplicate probes through limma avereps()
gene_ids <- sub("\\.\\d+$", "", rownames(exprs_mat))
exprs_mat <- avereps(exprs_mat, ID = gene_ids)

# Select only rows that have Entrez gene IDs
exprs_mat <- exprs_mat[!grepl("^ILMN_", rownames(exprs_mat)), ]

# Create the sample group factors
group <- ifelse(grepl("^S", colnames(exprs_mat)), "tumor", "normal")
group <- factor(group)

# Save expression data
exprs_mat %>%
  as.data.frame() %>%
  rownames_to_column("Entrez_Gene_ID") %>%
  write_tsv("GSE43795_exprs.tsv.gz")

# Save labels
tibble(Sample_ID = colnames(exprs_mat, group), Label = group) %>%
  write_tsv("GSE43795_labels.tsv.gz")

# Create the design matrix
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

# Fit the linear model
fit <- lmFit(exprs_mat, design)

# Perform differential expression analysis and get the number of differentially expressed probes
contrast_matrix <- makeContrasts(tumor - normal, levels=design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)
summary(decideTests(fit2))
gse43795_results <- topTable(fit2, number=Inf, adjust.method="BH") %>%
  rownames_to_column("Entrez_Gene_ID") %>%
  mutate(Entrez_Gene_ID = as.integer(Entrez_Gene_ID))

# Keep only significant rows (adj.p < 0.05 and fold change > 1)
gse43795_significant <- gse43795_results %>%
    filter(adj.P.Val < 0.05 & abs(logFC) > 1) %>%
    dplyr::select(Entrez_Gene_ID, logFC, adj.P.Val)

########################################
# Process E-MEXP-1914 data set. This file is in the GitHub repository.
# We extracted it from a legacy file on ArrayExpress.
# The data were generated using Agilent microarrays.
emexp_1914 = readRDS("E-MEXP-1914.eSet.rds")

# Get probe annotation through hgug4110b library:
x <- hgug4110bENTREZID
# Get the probe identifiers that are mapped to an ENTREZ Gene ID
mapped_probes <- mappedkeys(x)
# Convert it to a list
xx <- as.list(x[mapped_probes])
# Convert it to a tibble
emexp_1914_probe_annotation <- enframe(xx, name = "probe_ID", value = "Entrez_ID") %>%
    unnest(Entrez_ID)

# Manually construct E-MEXP-1914 into RGList object
RG <- new("RGList", list(
    R  = assayData(emexp_1914)$R,
    G  = assayData(emexp_1914)$G,
    Rb = assayData(emexp_1914)$Rb,
    Gb = assayData(emexp_1914)$Gb
))

RG$genes <- fData(emexp_1914)
RG$targets <- pData(emexp_1914)

# Background correction
RG <- limma::backgroundCorrect(RG, method = "normexp", offset = 50)

# Within-array normalization
MA <- normalizeWithinArrays(RG, method = "loess")

# Between-array normalization
MA <- normalizeBetweenArrays(MA, method = "Aquantile")

# Map Entrez gene IDs to feature data
feature_tibble <- rownames_to_column(emexp_1914@featureData@data, var = "ref_num") %>%
    dplyr::select(ref_num, `Reporter.Database.Entry.agilent_probe.`)

# Map Entrez gene IDs to expression matrix
expression_tibble <- as.data.frame(MA$M) %>%
    rownames_to_column(var = "ref_num")

# Join expression tibble with probe annotation tibble
combined_tibble <- inner_join(expression_tibble, feature_tibble, join_by(ref_num)) %>%
    dplyr::select(`Reporter.Database.Entry.agilent_probe.`, `Agilent46822-TSPP5`:`Agilent46820-TSPP2`) %>%
    dplyr::rename(probe_ID = `Reporter.Database.Entry.agilent_probe.`) %>%
    filter(grepl("^A_", probe_ID))

# Map probe-mapped expression tibble with Entrez gene ID
annotated_tibble <- inner_join(combined_tibble, emexp_1914_probe_annotation, join_by(probe_ID)) %>%
    dplyr::select(Entrez_ID, `Agilent46822-TSPP5`:`Agilent46820-TSPP2`)

# Get mean expression for duplicate genes
annotated_expr_mat <- as.matrix(annotated_tibble %>% dplyr::select(-Entrez_ID))
expr_gene <- avereps(annotated_expr_mat, ID = annotated_tibble$Entrez_ID)

# Save expression data.
expr_gene %>%
  as.data.frame() %>%
  rownames_to_column("Entrez_Gene_ID") %>%
  write_tsv("E-MEXP-1914_exprs.tsv.gz")

# Build the design matrix
design <- model.matrix(~ 1, data = data.frame(array = colnames(expr_gene)))

# Fit the model and do differential expression analysis
fit <- lmFit(expr_gene, design)
fit <- eBayes(fit)
emexp_1914_results <- topTable(fit, coef = 1, number = Inf, adjust.method="BH")  %>%
  rownames_to_column("Entrez_Gene_ID") %>%
  mutate(Entrez_Gene_ID = as.integer(Entrez_Gene_ID))

# Filter the significant genes
emexp_1914_significant <- emexp_1914_results %>%
    filter(adj.P.Val < 0.05 & abs(logFC) > 1) %>%
    dplyr::select(Entrez_Gene_ID, logFC, adj.P.Val)

#################################
# Get overlapping gene IDs from both data sets
emexp_1914_significant_vec <- pull(emexp_1914_significant, Entrez_Gene_ID)
gse43795_significant_vec <- pull(gse43795_significant, Entrez_Gene_ID)
overlapping_Entrez_ID <- intersect(emexp_1914_significant_vec, gse43795_significant_vec)
print(overlapping_Entrez_ID)
print(length(overlapping_Entrez_ID)) # Got 681 genes

# Check if overlapping IDs have same trend of fold change in both data sets
emexp_1914_681IDs <- emexp_1914_significant %>%
    filter(Entrez_Gene_ID %in% overlapping_Entrez_ID)  %>%
    dplyr::rename(emexp_1914_logFC = logFC) %>%
    dplyr::select(Entrez_Gene_ID, emexp_1914_logFC)

gse43795_681IDs <- gse43795_significant %>%
    filter(Entrez_Gene_ID %in% overlapping_Entrez_ID)  %>%
    dplyr::rename(gse43795_logFC = logFC) %>%
    dplyr::select(Entrez_Gene_ID, gse43795_logFC)

combined_681IDs <- inner_join(emexp_1914_681IDs, gse43795_681IDs, join_by(Entrez_Gene_ID))
combined_681IDs <- combined_681IDs %>%
    dplyr::mutate(same_sign = (emexp_1914_logFC > 1 & gse43795_logFC > 1) | (emexp_1914_logFC < -1 & gse43795_logFC < -1))

same_trend_overlapping_Entrez_ID <- combined_681IDs %>%
    filter(same_sign == TRUE) %>%
    pull(Entrez_Gene_ID)
print(length(same_trend_overlapping_Entrez_ID)) # Got 336 genes

# These 336 genes overlap between both mRNA datasets and have same sign of fold changes across both datasets
overlapping_336_genes <- combined_681IDs %>%
    filter(Entrez_Gene_ID %in% same_trend_overlapping_Entrez_ID)

#################################
# Map gene symbols to Entrez IDs using HGNC mappings.

download.file("https://zenodo.org/records/20549560/files/HGNC_mappings.tsv.gz?download=1", "gene_annotations.tsv.gz")
gene_annotations <- read_tsv("gene_annotations.tsv.gz", comment = "#") %>%
  dplyr::rename(Entrez_Gene_ID = `NCBI gene ID`,
                HGNC_Symbol = `Approved symbol`) %>%
  filter(!is.na(Entrez_Gene_ID)) %>%
  filter(!is.na(HGNC_Symbol)) %>%
  mutate(Entrez_Gene_ID = as.integer(Entrez_Gene_ID)) %>%
  dplyr::select(Entrez_Gene_ID, HGNC_Symbol)
write_tsv(gene_annotations, "gene_annotations.tsv.gz")

# # When running these codes, there might be connection errors occurring
# # If this happens, try restarting R session and re-running the codes
# mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", mirror = "useast")
# 
# gse43795_gene_map <- getBM(
#     attributes = c("entrezgene_id", "hgnc_symbol"),
#     filters = "entrezgene_id",
#     values = rownames(gse43795_results),
#     mart = mart
# )
# 
# emexp_1914_gene_map <- getBM(
#     attributes = c("entrezgene_id", "hgnc_symbol"),
#     filters = "entrezgene_id",
#     values = rownames(emexp_1914_results),
#     mart = mart
# )

gse43795_results <- left_join(gse43795_results, gene_annotations) %>%
  dplyr::select(Entrez_Gene_ID, HGNC_Symbol, logFC, P.Value, adj.P.Val)

emexp_1914_results <- left_join(emexp_1914_results, gene_annotations) %>%
  dplyr::select(Entrez_Gene_ID, HGNC_Symbol, logFC, P.Value, adj.P.Val)

# Merge gene map to the dataset
# gse43795_gene_map$entrezgene_id <- as.character(gse43795_gene_map$entrezgene_id)
# gse43795_results <- gse43795_results %>%
#     rownames_to_column(var = "Entrez_ID") %>%
#     left_join(gse43795_gene_map, by = c("Entrez_ID" = "entrezgene_id")) %>%
#     dplyr::select(Entrez_ID, hgnc_symbol, logFC, P.Value, adj.P.Val)
# 
# emexp_1914_gene_map$entrezgene_id <- as.character(emexp_1914_gene_map$entrezgene_id)
# emexp_1914_results <- emexp_1914_results %>%
#     rownames_to_column(var = "Entrez_ID") %>%
#     left_join(emexp_1914_gene_map, by = c("Entrez_ID" = "entrezgene_id")) %>%
#     dplyr::select(Entrez_ID, hgnc_symbol, logFC, P.Value, adj.P.Val)

# Write two result tibbles into tsv files and save them to differential_expression_results folder
if (!dir.exists("differential_expression_results")) {
    dir.create("differential_expression_results")
}
write_tsv(gse43795_results, "differential_expression_results/gse43795_differential_expression_results.tsv", na = "NA")
write_tsv(emexp_1914_results, "differential_expression_results/emexp_1914_differential_expression_results.tsv", na = "NA")

both_mRNA = inner_join(gse43795_results, emexp_1914_results, by = "Entrez_Gene_ID")
ggplot(both_mRNA, aes(x = logFC.x, y = logFC.y)) +
  geom_point() +
  theme_bw()