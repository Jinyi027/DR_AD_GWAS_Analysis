setwd("F:/6_coloc") 
library(coloc)
library(data.table)

master_risk_loci <- fread("risk_loci_processed.csv")
gwas_dr_data <- fread("F:/processed_data/DR.txt") 
dr_n_cases <- gwas_dr_data$Ncase[1]
dr_n_controls <- gwas_dr_data$Ncon[1]

secondary_diseases <- list(
  list(name = "AOA", file = "F:/processed_data/AOA.txt"),
  list(name = "GD", file = "F:/processed_data/GD.txt"),
  list(name = "HT", file = "F:/processed_data/HT.txt"),
  list(name = "MCTD", file = "F:/processed_data/MCTD.txt"),
  list(name = "MS", file = "F:/processed_data/MS.txt"),
  list(name = "PSO", file = "F:/processed_data/PSO.txt"),
  list(name = "RA", file = "F:/processed_data/RA.txt"),
  list(name = "UC", file = "F:/processed_data/UC.txt")
)

analyze_single_locus <- function(locus_info, gwas1_data, gwas2_data, gwas1_n_cases, gwas1_n_controls, gwas2_n_cases, gwas2_n_controls) {
  locus_chr <- locus_info$chromosome
  locus_start <- locus_info$start
  locus_end <- locus_info$end
  locus_name <- locus_info$risk_loci
  tryCatch({
    gwas2_rsids_in_region <- gwas2_data[CHR == locus_chr & POS >= locus_start & POS <= locus_end, SNP]
    common_rsids_here <- intersect(gwas2_rsids_in_region, gwas1_data$SNP)
    if(length(common_rsids_here) < 10) {
      cat("Analysis skipped due to too few common SNPs (", length(common_rsids_here), ")\n")
      return(data.table(Locus = locus_name, Chr = locus_chr, Start = locus_start, End = locus_end, Status = "Insufficient_SNPs", Common_SNPs = length(common_rsids_here), PPH4 = NA))
    }
    gwas1_locus <- gwas1_data[SNP %in% common_rsids_here][!duplicated(SNP)]
    gwas2_locus <- gwas2_data[SNP %in% common_rsids_here][!duplicated(SNP)]
    
    gwas1_locus <- gwas1_locus[match(common_rsids_here, gwas1_locus$SNP)]
    gwas2_locus <- gwas2_locus[match(common_rsids_here, gwas2_locus$SNP)]
    
    valid_idx1 <- is.finite(gwas1_locus$BETA) & is.finite(gwas1_locus$SE) & gwas1_locus$SE > 0
    valid_idx2 <- is.finite(gwas2_locus$BETA) & is.finite(gwas2_locus$SE) & gwas2_locus$SE > 0
    valid_idx <- valid_idx1 & valid_idx2 & gwas1_locus$CHR == gwas2_locus$CHR &
                 gwas1_locus$POS == gwas2_locus$POS &
                 ((gwas1_locus$ALT == gwas2_locus$ALT & gwas1_locus$REF == gwas2_locus$REF) |
                  (gwas1_locus$ALT == gwas2_locus$REF & gwas1_locus$REF == gwas2_locus$ALT))
    
    gwas1_locus <- gwas1_locus[valid_idx]
    gwas2_locus <- gwas2_locus[valid_idx]
    
    if(nrow(gwas1_locus) < 5) {
       return(data.table(Locus = locus_name, Chr = locus_chr, Start = locus_start, End = locus_end, Status = "Insufficient_Valid_SNPs", Common_SNPs = nrow(gwas1_locus), PPH4 = NA))
    }
    dataset1 <- list(
      pvalues = gwas1_locus$PVAL,
      N       = gwas1_n_cases + gwas1_n_controls,
      s       = gwas1_n_cases / (gwas1_n_cases + gwas1_n_controls),
      type    = "cc",
      beta    = gwas1_locus$BETA,
      varbeta = gwas1_locus$SE^2,
      snp     = gwas1_locus$SNP
    )
    
    dataset2 <- list(
      pvalues = gwas2_locus$PVAL,
      N       = gwas2_n_cases + gwas2_n_controls,
      s       = gwas2_n_cases / (gwas2_n_cases + gwas2_n_controls),
      type    = "cc",
      beta    = gwas2_locus$BETA,
      varbeta = gwas2_locus$SE^2,
      snp     = gwas2_locus$SNP
    )
    
    check_dataset(dataset1, req="s")
    check_dataset(dataset2, req="s")
    coloc_results <- coloc.abf(dataset1 = dataset1, dataset2 = dataset2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
    pph4 <- coloc_results$summary["PP.H4.abf"]
    detailed_results <- coloc_results$results[order(coloc_results$results$SNP.PP.H4, decreasing = TRUE),]
    best_snp <- detailed_results$snp[1]
    best_snp_pph4 <- detailed_results$SNP.PP.H4[1]
    
    if(!is.na(pph4) && pph4 > 0.7) { status <- "Significant_Colocalization" } 
    else if(!is.na(pph4) && pph4 > 0.5) { status <- "Moderate_Colocalization" } 
    else { status <- "No_Colocalization" }
    
    return(data.table(
      Locus = locus_name, Chr = locus_chr, Start = locus_start, End = locus_end,
      Status = status, Common_SNPs = nrow(gwas1_locus), PPH4 = round(pph4, 6),
      Best_SNP = best_snp, Best_SNP_PPH4 = round(best_snp_pph4, 6),
      PP_H0 = round(coloc_results$summary["PP.H0.abf"], 6),
      PP_H1 = round(coloc_results$summary["PP.H1.abf"], 6),
      PP_H2 = round(coloc_results$summary["PP.H2.abf"], 6),
      PP_H3 = round(coloc_results$summary["PP.H3.abf"], 6)
    ))
    
  }, error = function(e) {
    return(data.table(Locus = locus_name, Chr = locus_chr, Start = locus_start, End = locus_end,
                      Status = "Analysis_Failed", Error_Message = e$message))
  })
}

for (disease in secondary_diseases) {
  current_risk_loci <- master_risk_loci[secondary_disease == disease$name]
  if (nrow(current_risk_loci) == 0) {
      cat("skip", disease$name, "Reason: The corresponding locus cannot be found in 'risk_loci_processed.csv'\n")
      next 
  }
  gwas_secondary_data <- fread(disease$file)
  if ("P" %in% names(gwas_secondary_data)) setnames(gwas_secondary_data, "P", "PVAL")
  gwas_secondary_data <- gwas_secondary_data[!is.na(SNP) & SNP != ""]

  secondary_n_cases <- gwas_secondary_data$Ncase[1]
  secondary_n_controls <- gwas_secondary_data$Ncon[1]
  all_results_for_this_pair <- list()
  
  for(i in 1:nrow(current_risk_loci)) {
    result <- analyze_single_locus(
      locus_info = current_risk_loci[i,], 
      gwas1_data = gwas_dr_data, 
      gwas2_data = gwas_secondary_data,
      gwas1_n_cases = dr_n_cases,
      gwas1_n_controls = dr_n_controls,
      gwas2_n_cases = secondary_n_cases,
      gwas2_n_controls = secondary_n_controls
    )
    
    all_results_for_this_pair[[i]] <- result
  }
  
  final_results <- rbindlist(all_results_for_this_pair, fill = TRUE)
  output_filename <- paste0("DR_vs_", disease$name, "_coloc_results.csv")
  fwrite(final_results, output_filename)
  print(final_results[, .(Locus, Chr, Status, Common_SNPs, PPH4, Best_SNP)])
}





