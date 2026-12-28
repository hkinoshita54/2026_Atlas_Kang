# continued from 000_
# 2026-12-19

# Settings ----
## Make directories
analysis_step <- "010_QC"
wd <- getwd()
plot_path <- file.path(wd, "plot", analysis_step)
fp_path <- file.path(plot_path, "feature_plot")
res_path <- file.path(wd, "result", analysis_step)
fs::dir_create(c(plot_path, res_path, fp_path))

## load packages
library(tidyverse)
library(Seurat)
source("scripts/Rscripts/helpers/harmonize_symbols.R")

# Create a Seurat object with patient data ----
pts_data <- openxlsx2::read_xlsx("data/13059_2022_2828_MOESM2_ESM_added_missing.xlsx", start_row = 3)
pts_data$`Donor ID` <- sub(pattern = "D", replacement = "", pts_data$`Donor ID`)
pts_data <- pts_data %>% select(
  patient = `Donor ID`,
  Lauren = `Lauren Classification`,
  TCGA = `TCGA Molecular Grouping`,
  ACRG = ACRG
)

gsm_sample <- openxlsx2::read_xlsx("data/gsm_sample.xlsx") # this table is created manually from geo web page
gsm_sample$Sample <- sub(".*D(\\d+)_(\\w)$", "\\1\\2", gsm_sample$Sample)

meta <- read_delim("data/GSE206785_metadata.txt.gz")
### > cell barcodes are not provided in this meta data, so they are not usable
### > keep the information on Platform (SC3P or SC5P)
meta <- meta %>% select(Sample, Platform) %>% distinct() 

mtx <- readRDS("data/GSE206785_raw_matrix.rds")
seu <- CreateSeuratObject(counts = mtx, min.cells = 3, min.features = 200)

## organize metadata
seu$orig.ident <- colnames(seu) %>% strsplit("-") %>% lapply("[",3) %>% unlist()
seu$dataset <- "GSE206785"
seu[[]] <- left_join(seu[[]], gsm_sample, by = c("orig.ident" = "Sample"))
seu[[]] <- left_join(seu[[]], meta, by = c("orig.ident" = "Sample"))
seu$patient <- gsub(pattern = "[A-Z]", replacement = "", seu$orig.ident)
seu$tissue_type <- gsub("[0-9]", "", seu$orig.ident)
seu[[]] <- left_join(seu[[]], pts_data, by = c("patient" = "patient"))
seu$sample <- seu$orig.ident
seu[[]] <- mutate_if(seu[[]], is.character, as.factor)
str(seu[[]])

saveRDS(seu, "out_data/RDSfiles/seu_010_raw.RDS")

# initial QC ----
Idents(seu) <- "orig.ident"
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0) 
ggsave("QC_vln_unfil.png", path = plot_path, width = 25, height = 3, units = "in", dpi = 150)
### > looks like it is already filtered based on percent.mt
table(seu$orig.ident)
# seu <- subset(seu, subset = orig.ident == "180305N", invert = TRUE) # remove sample with only 2 cells

# DoubletFinder ----
seu_raw <- seu
seu_list <- SplitObject(seu, split.by = "orig.ident")
source("scripts/Rscripts/helpers/DoubletFinder.R")

# Transfer DoubletFinder classifications ----
seu <- seu_raw
seu$doublet_finder <- NA_character_

for (sn in names(seu_list)) {
  cells <- colnames(seu_list[[sn]])
  seu$doublet_finder[cells] <- as.character(seu_list[[sn]]$doublet_finder)
}

# Filter doublet ----
table(seu$doublet_finder, useNA = "ifany")
seu_unfilt <- seu
table(seu$orig.ident, seu$doublet_finder, useNA = "ifany")
seu <- seu[, is.na(seu$doublet_finder) | seu$doublet_finder == "Singlet"]
Idents(seu) <- "orig.ident"
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0)
ggsave("QC_vln_singlet.png", path = plot_path, width = 25, height = 3, units = "in", dpi = 150)

# harmonize symbols ----
seu <- harmonize_symbols(seu)
write_csv(seu@misc$symbol_mapping, file.path(res_path, "HGNC_mapping.csv"))
write_csv(seu@misc$symbol_issues, file.path(res_path, "HGNC_issues.csv"))

# Save filtered object ----
saveRDS(seu, file.path("out_data/RDSfiles", "seu_011_singlet.RDS"))
