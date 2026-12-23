################################## 
## 1_data_filtering                
################################## 

rm(list=ls())
library(TwoSampleMR)
library(ieugwasr)
library(data.table)
library(dplyr)

disease_names <- c("CD","IBD","UC","MS","PSC","MCTD","AOA","COA","GD", "HT","PBC","PSO","SjS","RA")
input_dir  <- "F:/13_MR/1_TSMR_data_processed"
pval_dir   <- "F:/13_MR/2_p_5e-8"
output_dir <- "F:/13_MR/3_p_LD_F"

dir.create(pval_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
summary_results <- data.frame(Disease=character(), Pval=integer(), Clump=integer(), F_filter=integer())

for (name in disease_names) {
  file_name <- paste0(name, ".txt")
  gwas <- fread(file.path(input_dir, file_name))
  pcut <- gwas[PVAL < 5e-8, ]
  write.csv(pcut, file.path(pval_dir, paste0(name, "_pval_filter.csv")), row.names=FALSE)
  
  if (nrow(pcut) == 0) {
    summary_results <- rbind(summary_results, data.frame(Disease=name, Pval=0, Clump=NA, F_filter=NA))
    next
  }
  
  exp_dat <- pcut %>%
    rename(pval.exposure=PVAL, chr=CHR, pos=POS, beta.exposure=BETA,
           se.exposure=SE, effect_allele.exposure=ALT, other_allele.exposure=REF) %>%
    mutate(id.exposure=name, chr=as.integer(chr)) %>%
    select(SNP, chr, pos, effect_allele.exposure, other_allele.exposure,
           beta.exposure, se.exposure, pval.exposure, id.exposure)
  
  clumped <- clump_data(dat=exp_dat, clump_r2=0.001, clump_kb=10000, pop="EUR")

  if (is.null(clumped) || nrow(clumped)==0) {
    summary_results <- rbind(summary_results, data.frame(Disease=name, Pval=nrow(pcut), Clump=0, F_filter=NA))
    next
  }
  n_clump <- nrow(clumped)
  
  clumped <- clumped %>% mutate(F_statistic=(beta.exposure^2)/(se.exposure^2)) %>% filter(F_statistic>10)
  write.csv(clumped, file.path(output_dir, paste0(name, "_final_snps.csv")), row.names=FALSE)
  
  summary_results <- rbind(summary_results, data.frame(Disease=name, Pval=nrow(pcut), Clump=n_clump, F_filter=nrow(clumped)))
}

write.csv(summary_results, file.path(output_dir, "IV_screening_summary.csv"), row.names=FALSE)


################################## 
## 2_harmonization                
################################## 

rm(list=ls())
library(TwoSampleMR)
library(data.table)
library(dplyr)

diseases <- c("CD","IBD","UC","MS","PSC","MCTD","AOA","COA","GD", "HT","PBC","PSO","SjS","RA")
base_exposure_path <- "F:/13_MR/3_p_LD_F/"
base_output_path <- "F:/13_MR/4_harmonized_data/"
dir.create(base_output_path, recursive=TRUE, showWarnings=FALSE)
dr_outcome <- fread("F:/13_MR/1_TSMR_data_processed/DR.txt") %>%
  rename(
    SNP = SNP,
    beta.outcome = BETA,
    se.outcome = SE,
    effect_allele.outcome = ALT,
    other_allele.outcome = REF,
    pval.outcome = PVAL
  ) %>%
  mutate(
    id.outcome = "DR",
    outcome = "DR"
  ) %>%
  select(SNP, beta.outcome, se.outcome, effect_allele.outcome, other_allele.outcome, id.outcome, outcome)

for (disease in diseases) {
  exposure_file <- paste0(base_exposure_path, disease, "_final_snps.csv")
  exposure_data <- fread(exposure_file) %>%
    rename(
      SNP = SNP,
      beta.exposure = beta.exposure,
      se.exposure = se.exposure,
      effect_allele.exposure = effect_allele.exposure,
      other_allele.exposure = other_allele.exposure,
      id.exposure = id.exposure
    ) %>%
    mutate(
      exposure = disease
    ) %>%
    select(SNP, beta.exposure, se.exposure, effect_allele.exposure, other_allele.exposure, id.exposure, exposure)
  harmonized_data <- harmonise_data(
    exposure_dat = exposure_data,
    outcome_dat = dr_outcome,
    action = 2
  )
  output_file <- paste0(base_output_path, disease, "_harmonized_data.csv")
  write.csv(harmonized_data, output_file, row.names = FALSE)
}



################################## 
## 3_pleiotropy_test               
################################## 

library(TwoSampleMR)
library(MRPRESSO)
library(dplyr)

diseases <- c("CD","IBD","UC","MS","PSC","MCTD","AOA","COA","GD","HT","PBC","PSO","SjS","RA")
input_dir <- "F:/13_MR/4_harmonized_data/"
output_dir <- "F:/13_MR/5_pleiotropy_test/"
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)

for (disease in diseases) {
  file_path <- paste0(input_dir, disease, "_harmonized_data.csv")
  harmonized_data <- read.csv(file_path, header = TRUE) %>% filter(mr_keep)
  egger_intercept <- mr_pleiotropy_test(harmonized_data)
  write.csv(egger_intercept, paste0(output_dir, disease, "_egger_pleiotropy.csv"), row.names = FALSE)
  if (nrow(harmonized_data) < 4) {
    cat(disease, "Too few SNPs for MR-PRESSO\n")
    next
  }
  presso_data <- data.frame(
    row.names = harmonized_data$SNP,
    bx = harmonized_data$beta.exposure,
    by = harmonized_data$beta.outcome,
    bxse = harmonized_data$se.exposure,
    byse = harmonized_data$se.outcome
  )
  seed <- if (disease == "RA") 202612011 else 202610260 + match(disease, diseases)
  presso_result <- tryCatch({
    mr_presso(
      BetaOutcome = "by",
      BetaExposure = "bx",
      SdOutcome = "byse",
      SdExposure = "bxse",
      data = presso_data,
      OUTLIERtest = TRUE,
      DISTORTIONtest = TRUE,
      seed = seed,
      NbDistribution = 10000,
      SignifThreshold = 0.05
    )
  }, error = function(e) {
    stop(e)
  })
  if (!is.null(presso_result)) {
    corrected <- presso_result[[1]]
    corrected$OR <- exp(corrected[[3]])
    outliers <- presso_result[[2]][["Distortion Test"]][["Outliers Indices"]]
    n <- nrow(presso_data)
    n_left <- n - length(outliers)
    critical <- c(qt(0.975, n-1), if (n_left > 1) qt(0.975, n_left-1) else NA)
    corrected$CI_lower <- exp(corrected[[3]] - critical * corrected[[4]])
    corrected$CI_upper <- exp(corrected[[3]] + critical * corrected[[4]])
    write.csv(corrected, paste0(output_dir, disease, "_MR_PRESSO_effects.csv"), row.names = FALSE)
    global_test <- presso_result$`MR-PRESSO results`$`Global Test`
    write.csv(global_test, paste0(output_dir, disease, "_MR_PRESSO_global_test.csv"), row.names = FALSE)
    outlier_test <- presso_result$`MR-PRESSO results`$`Outlier Test`
    if (!is.null(outlier_test)) {
      print(paste(disease, "MR-PRESSO outlier detection results:"))
      print(outlier_test)
      write.csv(outlier_test, paste0(output_dir, disease, "_MR_PRESSO_outlier_test.csv"), row.names = FALSE)
    } else {
      cat(disease, "No SNP-level outlier test performed\n")
    }
    distortion_test <- presso_result$`MR-PRESSO results`$`Distortion Test`
    if (!is.null(distortion_test)) {
      print(paste(disease, "The effect correction results of MR-PRESSO after removing outliers:"))
      print(distortion_test)
      if (is.numeric(outliers)) distortion_test$SNP <- harmonized_data$SNP[outliers]
      write.csv(as.data.frame(distortion_test), paste0(output_dir, disease, "_MR_PRESSO_distortion_test.csv"), row.names = FALSE)
    }
    
  } else {
    cat(disease, "The MR-PRESSO result is empty. Skip the saving process.\n")
  }
}



################################## 
## 4_heterogeneity_test            
################################## 

setwd("F:/13_MR/4_harmonized_data")
library(TwoSampleMR)
library(dplyr)

diseases <- c("CD","IBD","UC","MS","PSC","MCTD","AOA","COA","GD", "HT","PBC","PSO","SjS","RA")
output_dir <- "F:/13_MR/6_heterogeneity_test/"
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)

for (disease in diseases) {
  input_file <- paste0(disease, "_harmonized_data.csv")
  harmonized_data <- read.csv(input_file, header = TRUE) %>% filter(mr_keep)
  heterogeneity_results <- mr_heterogeneity(
    dat = harmonized_data,
    method_list = c("mr_ivw", "mr_egger_regression")
  )
  output_file <- paste0(output_dir, disease, "_heterogeneity.csv")
  write.csv(heterogeneity_results, output_file, row.names = FALSE)
}


################################## 
## 5_TwoSampleMR                   
################################## 

rm(list=ls())
library(TwoSampleMR)
library(data.table)
library(dplyr)
library(ggplot2)

disease_list <- c("CD","IBD","UC","MS","PSC","MCTD","AOA","COA","PBC","PSO","RA","GD","HT","SjS")
dir_input   <- "F:/13_MR/4_harmonized_data"
dir_result  <- "F:/13_MR/7_main_analysis/1_MRresult"
dir_scatter <- "F:/13_MR/7_main_analysis/2_scatter_plot"
dir_funnel  <- "F:/13_MR/7_main_analysis/3_funnel_plot"
for(p in c(dir_result, dir_scatter, dir_funnel)) if(!dir.exists(p)) dir.create(p, recursive=TRUE)

colors    <- c("IVW"="#D55E00","MR-Egger"="#009E73","Weighted Median"="#0072B2","Maximum Likelihood"="#CC79A7")
linetypes <- c("IVW"="solid","MR-Egger"="dashed","Weighted Median"="longdash","Maximum Likelihood"="dotdash")

for (disease in disease_list) {
  
  input_file <- file.path(dir_input, paste0(disease, "_harmonized_data.csv"))
  if (!file.exists(input_file)) next
  
  dat <- read.csv(input_file) %>% filter(mr_keep == TRUE)
  if (nrow(dat) < 3) next
  file_id <- if (disease == "PSO") "PSO_log" else disease
  set.seed(if (disease == "RA") 202612011 else 20261016 + sum(utf8ToInt(file_id)))
  res <- mr(dat, method_list=c("mr_ivw_mre","mr_ivw_fe","mr_egger_regression",
                                "mr_weighted_median","mr_two_sample_ml","mr_simple_median"))
  critical <- ifelse(res$method == "MR Egger", qt(0.975, nrow(dat)-2), qnorm(0.975))
  res %>% mutate(OR=exp(b), CI_lower=exp(b-critical*se), CI_upper=exp(b+critical*se)) %>%
    select(id.exposure, id.outcome, method, nsnp, b, se, OR, CI_lower, CI_upper, pval) %>%
    write.csv(file.path(dir_result, paste0(disease,"_MR_result.csv")), row.names=FALSE)
  get_b <- function(pattern) tryCatch(res[grep(pattern, res$method), "b"][1], error=function(e) NA)
  Q_p <- mr_heterogeneity(dat, method_list = "mr_ivw")$Q_pval
  b_ivw <- get_b(ifelse(Q_p < 0.10, "multiplicative random effects", "fixed effects"))
  if (is.na(b_ivw)) next
  pleio <- mr_pleiotropy_test(dat)
  int_egger <- pleio$egger_intercept[1]
  lines_df <- data.frame(
    Method = c("IVW","MR-Egger","Weighted Median","Maximum Likelihood"),
    Slope  = c(b_ivw, get_b("MR Egger"), get_b("Weighted median"), get_b("Maximum likelihood")),
    Intercept = c(0, int_egger, 0, 0)
  ) %>% filter(!is.na(Slope)) %>% mutate(Method=factor(Method, levels=names(colors)))
  
  plot_dat <- dat
  flip <- plot_dat$beta.exposure < 0
  plot_dat$beta.outcome[flip] <- -plot_dat$beta.outcome[flip]
  plot_dat$beta.exposure <- abs(plot_dat$beta.exposure)
  p1 <- ggplot(plot_dat, aes(x=beta.exposure, y=beta.outcome)) +
    geom_hline(yintercept=0, linetype="dashed", color="grey70") +
    geom_vline(xintercept=0, linetype="dashed", color="grey70") +
    geom_abline(data=lines_df, aes(slope=Slope, intercept=Intercept, color=Method, linetype=Method), linewidth=1) +
    geom_errorbar(aes(ymin=beta.outcome-se.outcome, ymax=beta.outcome+se.outcome), color="grey60", width=0) +
    geom_errorbarh(aes(xmin=beta.exposure-se.exposure, xmax=beta.exposure+se.exposure), color="grey60", height=0) +
    geom_point(size=3, color="black", alpha=0.6) +
    scale_color_manual(values=colors) + scale_linetype_manual(values=linetypes) +
    labs(x=paste0("SNP effect on ",disease), y="SNP effect on DR") +
    theme_bw() + theme(
      panel.grid.major=element_line(colour="grey90",linetype="dotted"),
      panel.grid.minor=element_line(colour="grey95",linetype="dotted"),
      axis.text=element_text(size=12,color="black"), axis.title=element_text(size=14,color="black"),
      legend.position=c(0.80,0.15), legend.background=element_blank(),
      legend.key=element_blank(), legend.title=element_blank(), legend.text=element_text(size=10))
  ggsave(file.path(dir_scatter, paste0(disease,"_MR_scatter.pdf")), p1, width=6, height=5.5)
  
  funnel_df <- mr_singlesnp(dat) %>% filter(!grepl("All -", SNP))
  p2 <- ggplot(funnel_df, aes(x=b, y=1/se)) +
    geom_errorbarh(aes(xmin=b-1.96*se, xmax=b+1.96*se), height=0, color="grey60", alpha=0.6) +
    geom_point(color="grey30", size=2) +
    geom_vline(xintercept=b_ivw, color="red", linetype="dashed", linewidth=0.8) +
    labs(x="Individual causal effect", y="1/(SE of causal effect)") +
    theme_bw() + theme(
      panel.grid.major=element_line(colour="grey90",linetype="dotted"), panel.grid.minor=element_blank(),
      axis.text=element_text(color="black",size=12), axis.title=element_text(color="black",size=14))
  ggsave(file.path(dir_funnel, paste0(disease,"_MR_funnel_with_errorbars.pdf")), p2, width=6, height=5.5)
}



################################## 
## 6_leave_one_out                   
################################## 

library(TwoSampleMR)
library(ggplot2)
library(dplyr)
disease_list <- c("CD","IBD","UC","MS","PSC","MCTD","AOA","COA","GD", "HT","PBC","PSO","SjS","RA")
dir.create("F:/13_MR/8_leave_one_out", recursive=TRUE, showWarnings=FALSE)
for (disease in disease_list) {
  harmonized_file <- paste0("F:/13_MR/4_harmonized_data/", disease, "_harmonized_data.csv")  
  harmonized_data <- read.csv(harmonized_file, header = TRUE) %>% filter(mr_keep)
  if (nrow(harmonized_data) < 3) next
  Q_p <- mr_heterogeneity(harmonized_data, method_list = "mr_ivw")$Q_pval
  ivw_method <- if (Q_p < 0.10) mr_ivw_mre else mr_ivw_fe
  setwd("F:/13_MR/8_leave_one_out")
  loo_results <- tryCatch({
    mr_leaveoneout(dat = harmonized_data, method = ivw_method)
  }, error = function(e) {
    stop(e)
  })
  if (is.null(loo_results)) {
    next
  }
  loo_summary <- loo_results %>%
    select(SNP, b, se, p, id.exposure, id.outcome) %>%
    mutate(
      `95%CI_lower` = b - 1.96 * se,
      `95%CI_upper` = b + 1.96 * se
    )
  csv_file <- paste0(disease, "_leave_one_out_results.csv")
  write.csv(loo_summary, csv_file, row.names = FALSE)
  pdf_file <- paste0(disease, "_leave_one_out.pdf")
  tryCatch({
    pdf(file = pdf_file, width = 7, height = 8, bg = "white")
    print(mr_leaveoneout_plot(loo_results)[[1]])
    dev.off()
  }, error = function(e) {
    if (dev.cur() > 1) dev.off()
    stop(e)
  })
}




