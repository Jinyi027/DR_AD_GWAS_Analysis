library(data.table)
library(pbapply)

setwd("F:/4_placo")
dir.create("placo_result", showWarnings = FALSE)
source("PLACO_v0.1.1.R")

start_time <- Sys.time()

setwd("F:/processed_data")
dr_data <- data.frame(fread("DR.txt", header = TRUE))
if ("P" %in% names(dr_data)) names(dr_data)[names(dr_data) == "P"] <- "PVAL"
dr_data$Z <- dr_data$BETA / dr_data$SE

disease_files <- c( "UC.txt", "MS.txt", "MCTD.txt", "AOA.txt", "PSO.txt", "RA.txt", "GD.txt", "HT.txt")

total_diseases <- length(disease_files)

setwd("F:/processed_data")
for (i in 1:total_diseases) {
  disease_file <- disease_files[i]
  disease_name <- tools::file_path_sans_ext(basename(disease_file))
  current_time <- Sys.time()
  elapsed_time <- difftime(current_time, start_time, units = "min")
  if (i > 1) {
    avg_time_per_disease <- elapsed_time / (i - 1)
    remaining_time <- avg_time_per_disease * (total_diseases - i)
  }
  disease_start_time <- Sys.time()
  disease_data <- data.frame(fread(disease_file, header = TRUE))
  if ("P" %in% names(disease_data)) names(disease_data)[names(disease_data) == "P"] <- "PVAL"
  disease_data$Z <- disease_data$BETA / disease_data$SE
  merged_data <- merge(dr_data, disease_data, by = "SNP", suffixes = c(".dr", ".dis"))
  index_match <- with(merged_data, REF.dr == REF.dis & ALT.dr == ALT.dis)
  index_flip <- with(merged_data, REF.dr == ALT.dis & ALT.dr == REF.dis)
  merged_data$Z.dis[which(index_flip)] <- -merged_data$Z.dis[which(index_flip)]
  merged_data <- subset(merged_data, CHR.dr == CHR.dis & POS.dr == POS.dis & (index_match | index_flip))
  merged_data$Z2.dr <- merged_data$Z.dr^2
  merged_data$Z2.dis <- merged_data$Z.dis^2
  ind_dr <- which(merged_data$Z2.dr > 80)
  if (length(ind_dr) > 0) { 
    merged_data <- merged_data[-ind_dr, ] 
  }
  ind_dis <- which(merged_data$Z2.dis > 80)
  if (length(ind_dis) > 0) { 
    merged_data <- merged_data[-ind_dis, ] 
  }

  Z_matrix <- as.matrix(merged_data[, c("Z.dr", "Z.dis")])
  P_matrix <- as.matrix(merged_data[, c("PVAL.dr", "PVAL.dis")])
  colnames(Z_matrix) <- paste("Z", 1:2, sep = "")
  colnames(P_matrix) <- paste("P", 1:2, sep = "")

  VarZ <- var.placo(Z_matrix, P_matrix, p.threshold = 1e-4)
  p <- nrow(merged_data)

  placo_start_time <- Sys.time()
  out <- pbsapply(1:p, function(i) unlist(placo(Z = Z_matrix[i, ], VarZ = VarZ)))
  placo_elapsed <- difftime(Sys.time(), placo_start_time, units = "min")
  placo_results <- t(out)
  placo_data <- data.frame(merged_data, placo_results)
  placo_data$N_com <- (placo_data$N.dr + placo_data$N.dis) / 2

  final_results <- placo_data[, c("SNP", "CHR.dr", "POS.dr",
                                 "REF.dr", "ALT.dr",
                                 "PVAL.dr", "PVAL.dis", 
                                 "T.placo", "p.placo", "N_com")]
  
  output_file <- paste0("F:/4_placo/placo_result/DR_vs_", disease_name, ".txt.gz")
  fwrite(
    final_results,
    output_file,
    row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE
  )

  pleio_hits <- subset(final_results, !is.na(p.placo) & p.placo < 5e-8)
  pleio_hits_unique <- pleio_hits[!duplicated(pleio_hits$SNP), ]
  sig_output_file <- paste0("F:/4_placo/placo_result/DR_vs_", disease_name, "_sig.csv")
  fwrite(pleio_hits_unique, sig_output_file)

  disease_elapsed <- difftime(Sys.time(), disease_start_time, units = "min")
}

total_elapsed <- difftime(Sys.time(), start_time, units = "min")

