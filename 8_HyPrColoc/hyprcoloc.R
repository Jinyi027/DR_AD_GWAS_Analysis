library(data.table)
library(ieugwasr)
library(hyprcoloc)

base_path <- "F:/12_hyprcoloc/2_data/"
region_path <- paste0(base_path, "region/")
immune_path <- paste0(base_path, "immune_full/")
dir.create(immune_path, showWarnings=FALSE)

traits <- c("MCTD","AOA","GD","HT","MS","PSO","RA","UC")

regions <- lapply(traits, function(t) fread(paste0(region_path,t,".csv")))
names(regions) <- traits
all_regions <- unique(rbindlist(regions), by=c("chr","start","end"))
region_strings <- paste0(all_regions$chr,":",all_regions$start,"-",all_regions$end)
immune_ids <- paste0("ebi-a-GCST", sprintf("%08d", 90001391:90002121))

for (j in seq_along(immune_ids)) {
  imm_id <- immune_ids[j]
  save_file <- paste0(immune_path, imm_id, ".csv")
  if (file.exists(save_file)) next
  
  all_data <- list()
  for (k in seq_along(region_strings)) {
    result <- associations(variants=region_strings[k], id=imm_id, proxies=0)
    if (!is.data.frame(result)) stop(imm_id, " ", region_strings[k])
    if (!is.null(result) && nrow(result)>0) all_data[[k]] <- as.data.table(result)
    Sys.sleep(0.15)
  }
  
  if (length(all_data)==0) stop(imm_id, " returned no data")
  fwrite(unique(rbindlist(all_data, fill=TRUE), by="rsid"), save_file)
}


DR <- fread(paste0(base_path,"DR.txt"))[, .(SNP,CHR,POS,ALT,REF,BETA,SE)]
immune_files <- paste0(immune_ids, ".csv")
final_results_list <- list()
res_counter <- 1

for (ad_trait in traits) {
  ad_file <- paste0(base_path, ad_trait, ".txt")
  ad_gwas <- fread(ad_file)[, .(SNP,CHR,POS,ALT,REF,BETA,SE)]
  region_file <- regions[[ad_trait]]
  
  base_combined <- merge(DR, ad_gwas, by="SNP", suffixes=c(".DR",".AD"))
  idx_match <- (base_combined$ALT.DR==base_combined$ALT.AD) & (base_combined$REF.DR==base_combined$REF.AD)
  idx_flip  <- (base_combined$ALT.DR==base_combined$REF.AD) & (base_combined$REF.DR==base_combined$ALT.AD)
  base_combined[idx_flip, BETA.AD := -BETA.AD]
  base_combined <- base_combined[(idx_match | idx_flip) & CHR.DR == CHR.AD & POS.DR == POS.AD]
  
  for (i in seq_len(nrow(region_file))) {
    base_locus <- base_combined[CHR.DR==region_file$chr[i] & POS.DR>=region_file$start[i] & POS.DR<=region_file$end[i]]
    if (nrow(base_locus)<10) next
    
    for (imm_file in immune_files) {
      imm_id <- gsub("\\.csv$","",imm_file)
      imm_data <- fread(paste0(immune_path,imm_file))
      if (is.null(imm_data) || nrow(imm_data)==0 || !"rsid" %in% names(imm_data)) next
      
      imm_dt <- imm_data[, .(SNP=rsid, ALT=ea, REF=nea, BETA=beta, SE=se)]
      gwas_3way <- merge(base_locus, imm_dt, by="SNP")
      if (nrow(gwas_3way)<5) next
      
      idx_m <- (gwas_3way$ALT.DR==gwas_3way$ALT) & (gwas_3way$REF.DR==gwas_3way$REF)
      idx_f <- (gwas_3way$ALT.DR==gwas_3way$REF) & (gwas_3way$REF.DR==gwas_3way$ALT)
      gwas_3way[idx_f, BETA := -BETA]
      gwas_3way <- gwas_3way[idx_m | idx_f]
      if (nrow(gwas_3way)<5) next
      
      gwas_3way <- na.omit(gwas_3way, cols=c("BETA.DR","BETA.AD","BETA","SE.DR","SE.AD","SE"))
      if (nrow(gwas_3way)<5) next
      
      betas <- as.matrix(gwas_3way[, .(BETA.DR, BETA.AD, BETA)])
      ses   <- as.matrix(gwas_3way[, .(SE.DR, SE.AD, SE)])
      rownames(betas) <- rownames(ses) <- gwas_3way$SNP
      
      res <- hyprcoloc(betas, ses, trait.names=c("DR",ad_trait,imm_id), snp.id=gwas_3way$SNP)
      if (is.null(res) || is.null(res$results) || nrow(res$results)==0) next
      
      top_res <- as.data.table(res$results)[posterior_prob > 0.7]
      keep <- vapply(strsplit(as.character(top_res$traits), ","), function(x) {
        length(x) == 3 && setequal(trimws(x), c("DR", ad_trait, imm_id))
      }, logical(1))
      top_res <- top_res[which(keep)]
      if (nrow(top_res)>0) {
        top_res[, `:=`(AD_Trait=ad_trait, Immune_ID=imm_id, Locus=region_file$pos[i], CHR=region_file$chr[i], N_SNPs=nrow(gwas_3way))]
        final_results_list[[res_counter]] <- top_res
        res_counter <- res_counter + 1
      }
    }
  }
}

if (length(final_results_list)>0) fwrite(rbindlist(final_results_list, fill=TRUE), paste0(base_path,"HyPrColoc_Results.csv"))


library(ggplot2)
library(data.table)
base_path <- "F:/12_hyprcoloc/2_data/"
# Add immune cell names and panels before plotting.
dt <- fread(paste0(base_path, "HyPrColoc_ThreeWay.csv"))

dt[, `:=`(
  Locus_label = paste0("chr", sub("_",":",Loci)),
  Disease = gsub("DR&","",`Trait pairs`),
  Cell_short = gsub(" Absolute Count"," (AC)",`Immune cell`)
)]
dt[, Locus_order := factor(Locus_label, levels=c("chr7:28180556","chr8:142215809","chr10:81042475"))]

snp_map <- c("chr7:28180556"="chr7:28180556\n(rs1635852)",
             "chr8:142215809"="chr8:142215809\n(rs34664205)",
             "chr10:81042475"="chr10:81042475\n(rs1250544, rs1250546)")

p <- ggplot(dt, aes(x=Posterior_prob, y=reorder(Cell_short,Posterior_prob), color=Disease, shape=Panel)) +
  geom_point(size=4, alpha=0.95) +
  geom_vline(xintercept=0.7, linetype="dashed", color="grey50", linewidth=0.5) +
  facet_grid(Locus_order~., scales="free_y", space="free_y", labeller=labeller(Locus_order=function(x) snp_map[x])) +
  scale_color_manual(values=c("GD"="#BC4248","MS"="#507C9E"),
                     labels=c("GD"="Graves' disease","MS"="Multiple sclerosis"), name="Autoimmune\ndisease") +
  scale_shape_manual(values=c("B cell"=16,"cDC"=17,"Treg"=15,"TBNK"=18), name="Immune\npanel") +
  scale_x_continuous(limits=c(0.7,1.0), breaks=seq(0.7,1.0,0.1)) +
  labs(x="Posterior probability of colocalization", y=NULL,
       title="Three-way colocalization: DR, autoimmune disease, and immune cell") +
  theme_bw(base_size=12) +
  theme(plot.title=element_text(face="bold",size=13),
        strip.text.y=element_text(angle=0,face="bold",size=10),
        strip.background=element_rect(fill="grey95"),
        axis.text.y=element_text(size=9),
        legend.position="right", panel.grid.minor=element_blank())

ggsave(paste0(base_path,"Fig_main_dotplot.pdf"), p, width=9, height=5)



