library(data.table)
library(dplyr)
library(HDL)
library(doSNOW)

setwd("F:/processed_data")
LD.path <- "F:/20250828HDL/UKB_array_SVD_eigen90_extraction"

gwas1 <- as.data.frame(fread("DR.txt"))
traits <- c("CD", "IBD", "UC", "MS", "PSC", "MCTD", "AOA", "COA", "PBC", "PSO", "SjS", "RA", "GD", "HT", "SSc")

for (t in traits) {
  gwas2 <- as.data.frame(fread(paste0(t, ".txt")))
  res <- HDL.rg.parallel(gwas1, gwas2, LD.path, numCores = 4, eigen.cut = "automatic")
  
  final_df <- rbind(res$estimates.df, data.frame(Estimate = res$P, se = NA, row.names = "P_value"))
  write.csv(final_df, paste0("HDL_DR_", t, ".csv"), row.names = TRUE)
}


