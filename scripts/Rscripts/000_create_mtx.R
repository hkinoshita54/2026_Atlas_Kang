# read in matrix
# 2026-12-19

# the authors updated the project repository
# https://github.com/chriscainx/gastric-cancer/tree/main/00.Processed%20Data
# first download raw count matrix from github by using `download_kang_raw_counts.sh`

library(tidyverse)
library(data.table)
library(Matrix)

# Read raw UMI counts
dt <- fread("data/raw_counts.csv.gz")

# Extract row identifiers
ids <- dt[[1]]
dt[, (names(dt)[1]) := NULL]

# Convert to sparse matrix
mtx <- as.matrix(dt)
mtx <- Matrix(mtx, sparse = TRUE)
rownames(mtx) <- ids

# Check matrix
dim(mtx)
head(rownames(mtx))
head(colnames(mtx))
summary(mtx@x)

saveRDS(mtx, "data/GSE206785_raw_matrix.rds")
tools::md5sum("data/raw_counts.csv.gz")

# Raw count matrix downloaded on 2026-12-19
# File: data/raw_counts.csv.gz
# MD5: 5e63f81c894d98e0adb97583b5d5011c