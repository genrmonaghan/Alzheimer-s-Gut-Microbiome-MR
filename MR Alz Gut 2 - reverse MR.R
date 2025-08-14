install.packages("ggforestplot")
library(ggforestplot)
library(calibrate)
library(ggrepel)
library(ggthemes)
library(devtools)
library(TwoSampleMR)
library(MRInstruments)
library(openxlsx)
library(plyr) 
library(dplyr)
library(ggplot2)
library(png)
library(knitr)
library(patchwork)
library(purrr)
library(cowplot)
library(wesanderson)
library(readxl)
library(readr)
library(ggplot2)
library(dplyr)
library(stringr)
library(tidyverse)
library(RColorBrewer)

setwd("/Users/ah22023/Documents/Gut microbiome and Cogitive Function")
ReverseMR_Alz_results <- data.frame(read_csv("reverse MR/reverse MR results/reverse MR Alz/ReverseMR_Alz_results.csv"))
data.frame(ReverseMR_Alz_results) %>% rename("a"=1, "exposure"=2, "outcome"=3, "nsnp"=4, "method"=5, "b"=6, "se"=7, "p"=8) %>% 
  filter(p<(0.05/length(unique(ReverseMR_Alz_results$Alz_microbiome_mr_results.outcome))) )
ReverseMR_CAlz_results <- read_csv("reverse MR/reverse MR results/reverse MR CAlz/ReverseMR_CAlz_results.csv")
data.frame(ReverseMR_CAlz_results) %>% rename("a"=1, "exposure"=2, "outcome"=3, "nsnp"=4, "method"=5, "b"=6, "se"=7, "p"=8) %>% 
  filter(p<(0.05/(nrow(ReverseMR_CAlz_results)/4)))
ReverseMR_FI_results <- read_csv("reverse MR/reverse MR results/reverse MR FI/ReverseMR_FI_results.csv")
data.frame(ReverseMR_FI_results) %>% rename("a"=1, "exposure"=2, "outcome"=3, "nsnp"=4, "method"=5, "b"=6, "se"=7, "p"=8) %>% 
  filter(p<(0.05/(nrow(ReverseMR_FI_results)/4)))
ReverseMR_RT_results <- read_csv("reverse MR/reverse MR results/reverse MR RT/ReverseMR_RT_results.csv")
data.frame(ReverseMR_RT_results) %>% rename("a"=1, "exposure"=2, "outcome"=3, "nsnp"=4, "method"=5, "b"=6, "se"=7, "p"=8)  %>% 
  filter(p<(0.05/(nrow(ReverseMR_RT_results)/4)) )
length(unique(ReverseMR_Alz_results$Alz_microbiome_mr_results.outcome))


#### Fluid Intelligence ####
#Part 1
rm(list=ls())
setwd("~/Documents/Gut microbiome and Cogitive Function/reverse MR/")
bugs_t <- c(list.files("~/Documents/Gut microbiome and Cogitive Function/reverse MR/Alz_SNPs_from_FGFP/"))
bugs <- str_replace_all(bugs_t, c(".txt"), "")[-11]
FI_outcome_sig_clumped <- ( data.frame(read_csv("FI_outcome_sig_clumped.csv")) )[-c(1)]
FI_outcome_sig_formated <- format_data(FI_outcome_sig_clumped, type = "exposure", snps = NULL,header = TRUE, snp_col = "SNP",
                                       beta_col = "FI_BETA", se_col = "FI_SE", effect_allele_col = "FI_Effect_Allele", 
                                       other_allele_col = "FI_Other_Allele",  pval_col = "FI_P_LINREG", eaf_col = "FI_EAF", 
                                       min_pval = 1e-200, chr_col = "chr_name", pos_col = "FI_BP", log_pval = FALSE)
FI_outcome_sig_formated$exposure <- "Fluid Intelligence"
dim(FI_outcome_sig_formated)

#Part 2
outcome_list_FI <- list()
reverseMR_results_list_FI <- list()
reverseMR_het_results_list_FI <- list()
reverseMR_pleio_results_list_FI <- list()
for(i in bugs){
  
  # Read in outcome data
  location <- paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/Alz_SNPs_from_FGFP/", i, ".txt", sep = "")
  outcome <- read.table(location, sep="\t", header = T)  
  outcome$outcome <- i
  outcome$eaf = -9
  outcome$eaf <- ifelse((outcome$all_BB < outcome$all_AA), outcome$all_maf, (1-outcome$all_maf))
  outcome_restrict <- outcome[,c("rsid","snpid","chromosome","position","alleleA", "alleleB","frequentist_add_pvalue",
                                 "frequentist_add_beta_1","frequentist_add_se_1","outcome", "eaf")]
  assign(paste("out_",i,sep=""), outcome_restrict)
  outcome_list_FI[[i]] <- assign(i,outcome_restrict)
  
  # Format outcome data for analyses
  outcome_dat <- format_data(outcome_restrict, type = "outcome", snps = NULL, header = TRUE, snp_col = "rsid", 
                             phenotype_col = "outcome", beta_col = "frequentist_add_beta_1", 
                             se_col = "frequentist_add_se_1", effect_allele_col = "alleleB", other_allele_col = "alleleA",  
                             pval_col = "frequentist_add_pvalue", eaf_col = "eaf", min_pval = 1e-200, chr_col = "chromosome", 
                             pos_col = "position", log_pval = FALSE)
  
  # Harmonize between exposure and outcome data
  FI_microbiome_dat <- harmonise_data(FI_outcome_sig_formated, outcome_dat, action =2)
  
  # Run the MR analyses, heterogeneity statistics and pleiotropy tests
  FI_microbiome_mr_results <- mr(FI_microbiome_dat, method_list=c("mr_ivw","mr_weighted_median","mr_weighted_mode",
                                                                    "mr_egger_regression"))
  
  # Outputting each MR result into results_list
  a <- cbind.data.frame(FI_microbiome_mr_results$exposure, FI_microbiome_mr_results$outcome,FI_microbiome_mr_results$nsnp,
                        FI_microbiome_mr_results$method,FI_microbiome_mr_results$b,FI_microbiome_mr_results$se,
                        FI_microbiome_mr_results$pval)
  name <- paste("reverseMR_",i,sep="")
  reverseMR_results_list_FI[[paste("reverseMR_",i,sep="")]] <- assign(name,a)
  rm(a,name)
  
  # Heterogeneity statistics
  FI_microbiome_het <- mr_heterogeneity(FI_microbiome_dat)
  b <- cbind.data.frame(FI_microbiome_het$exposure, FI_microbiome_het$outcome, FI_microbiome_het$method, 
                        FI_microbiome_het$Q_pval)
  name <- paste("reverseMR_het_",i,sep="")
  reverseMR_het_results_list_FI[[paste("reverseMR_",i,sep="")]] <- assign(name, b)
  rm(b,name)
  
  # Pleiotropy tests
  FI_microbiome_pleio <- mr_pleiotropy_test(FI_microbiome_dat)
  c <- cbind.data.frame(FI_microbiome_pleio$exposure, FI_microbiome_pleio$outcome, FI_microbiome_pleio$egger_intercept, 
                        FI_microbiome_pleio$se, FI_microbiome_pleio$pval)
  name <- paste("reverseMR_",i,sep="")
  reverseMR_pleio_results_list_FI[[paste("reverseMR_",i,sep="")]] <- assign(name, c)
  rm(c,name) 
  
  # Scatter plot
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_FI_",i,"_scatter.png", sep=""))
  print(mr_scatter_plot(FI_microbiome_mr_results, FI_microbiome_dat))
  dev.off()
  
  # Forest plot
  reverseMR_single <- mr_singlesnp(FI_microbiome_dat)
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_FI_",i,"_forest.png", sep=""))
  print(mr_forest_plot(reverseMR_single))
  dev.off()
  
  # Funnel plot
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_FI_",i,"_funnel.png", sep=""))
  print(mr_funnel_plot(reverseMR_single))
  dev.off()
  
  # Leave one out analysis
  reverseMR_loo <- mr_leaveoneout(FI_microbiome_dat)
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_FI_",i,"_loo.png", sep=""))
  print(mr_leaveoneout_plot(reverseMR_loo))
  dev.off()
  
  # Remove objects before next iteration of loop
  rm(location, outcome, outcome_restrict, outcome_dat, FI_microbiome_dat, FI_microbiome_mr_results,i)
  
}

#Part 3
# Part 3a - all_outcomes_FI
all_outcomes_FI <- do.call(rbind, outcome_list_FI)
head(all_outcomes_FI)
dim(all_outcomes_FI)
all_outcomes_FI %>% filter(frequentist_add_pvalue < (0.05/nrow(FI_outcome_sig_formated)) )
all_outcomes_FI %>% filter(frequentist_add_pvalue < (5e-8) )
write.csv(all_outcomes_FI, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/ReverseMR_outcome_FI_results.csv")
# Part 3b - all_reverseMR_results_FI
all_reverseMR_results_FI <- do.call(rbind, reverseMR_results_list_FI)
rownames(all_reverseMR_results_FI) <- NULL
dim(all_reverseMR_results_FI)
write.csv(all_reverseMR_results_FI, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR FI/ReverseMR_FI_results.csv")
# Part 3c - all_reverseMR_het_results_FI
all_reverseMR_het_results_FI <- do.call(rbind, reverseMR_het_results_list_FI)
rownames(all_reverseMR_het_results_FI) <- NULL
dim(all_reverseMR_het_results_FI)
write.csv(all_reverseMR_het_results_FI, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR FI/ReverseMR_FI_het_results.csv")
# Part 3d - all_reverseMR_pleio_results_FI
all_reverseMR_pleio_results_FI <- do.call(rbind, reverseMR_pleio_results_list_FI)
rownames(all_reverseMR_pleio_results_FI) <- NULL
dim(all_reverseMR_pleio_results_FI)
write.csv(all_reverseMR_pleio_results_FI, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR FI/ReverseMR_FI_pleio_results.csv")

#Part 4
colnames(all_reverseMR_results_FI) <- c("exposure","outcome","nsnp","method","beta","se","pval")
head(all_reverseMR_results_FI)
fres <- all_reverseMR_results_FI[(all_reverseMR_results_FI$method=="Inverse variance weighted"),]
fres$lci <- fres$beta - (1.96*fres$se)
fres$uci <- fres$beta + (1.96*fres$se)
fres$sig <- fres$pval < 0.05/14
fres$category <-"<0.003571429"
fres$label <- fres$outcome
fres$observation <- 1:nrow(fres) 
head(fres)
dim(fres)
ggplot(data=fres, aes(y=observation, x=beta, xmin=lci, xmax=uci, colour=method)) +
  geom_point() + 
  geom_errorbarh(height=.1) +
  scale_y_continuous(breaks=1:nrow(fres), labels=fres$label) +
  labs(title="Effect of fluid intellgience on the gut microbiome", x="Beta", y = "Microbial trait (Hughes)") +
  geom_vline(xintercept=0, color="black", linetype="dashed", alpha=.5) +
  theme_classic()
ggsave("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR FI/forestplot_reverseMR_FI.png", width=7, height=8)
all_reverseMR_results_FI %>% filter(pval < (0.05/nrow(all_reverseMR_results_FI)))
all_reverseMR_results_FI %>% filter(pval == (min(pval)))
all_reverseMR_results_FI %>% filter(pval < (5e-8))

#### Reaction Time ####
#Part 1
rm(list=ls())
setwd("~/Documents/Gut microbiome and Cogitive Function/reverse MR/")
bugs_t <- c(list.files("~/Documents/Gut microbiome and Cogitive Function/reverse MR/Alz_SNPs_from_FGFP/"))
bugs <- str_replace_all(bugs_t, c(".txt"), "")[-11]
RT_outcome_sig_clumped <- ( data.frame(read_csv("RT_outcome_sig_clumped.csv")) )[-c(1)]
class(RT_outcome_sig_clumped$RT_log10P)
RT_outcome_sig_clumped$RT_P <- 10^-as.numeric(RT_outcome_sig_clumped$RT_log10P) 
RT_outcome_sig_formated <- format_data(RT_outcome_sig_clumped, type = "exposure", snps = NULL,header = TRUE, snp_col = "SNP",
                                       beta_col = "RT_BETA", se_col = "RT_SE", effect_allele_col = "RT_Effect_Allele", 
                                       other_allele_col = "RT_Other_Allele",  pval_col = "RT_P", eaf_col = "RT_EAF", 
                                       min_pval = 1e-200, chr_col = "chr_name", pos_col = "RT_BP", log_pval = FALSE)
RT_outcome_sig_formated$exposure <- "Reaction Time"
dim(RT_outcome_sig_formated)

#Part 2
outcome_list_RT <- list()
reverseMR_results_list_RT <- list()
reverseMR_het_results_list_RT <- list()
reverseMR_pleio_results_list_RT <- list()
for(i in bugs){
  
  # Read in outcome data
  location <- paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/Alz_SNPs_from_FGFP/", i, ".txt", sep = "")
  outcome <- read.table(location, sep="\t", header = T)  
  outcome$outcome <- i
  outcome$eaf = -9
  outcome$eaf <- ifelse((outcome$all_BB < outcome$all_AA), outcome$all_maf, (1-outcome$all_maf))
  outcome_restrict <- outcome[,c("rsid","snpid","chromosome","position","alleleA", "alleleB","frequentist_add_pvalue",
                                 "frequentist_add_beta_1","frequentist_add_se_1","outcome", "eaf")]
  assign(paste("out_",i,sep=""), outcome_restrict)
  outcome_list_RT[[i]] <- assign(i,outcome_restrict)
  
  # Format outcome data for analyses
  outcome_dat <- format_data(outcome_restrict, type = "outcome", snps = NULL, header = TRUE, snp_col = "rsid", 
                             phenotype_col = "outcome", beta_col = "frequentist_add_beta_1", 
                             se_col = "frequentist_add_se_1", effect_allele_col = "alleleB", other_allele_col = "alleleA",  
                             pval_col = "frequentist_add_pvalue", eaf_col = "eaf", min_pval = 1e-200, chr_col = "chromosome", 
                             pos_col = "position", log_pval = FALSE)
  
  # Harmonize between exposure and outcome data
  RT_microbiome_dat <- harmonise_data(RT_outcome_sig_formated, outcome_dat, action =2)
  
  # Run the MR analyses, heterogeneity statistics and pleiotropy tests
  RT_microbiome_mr_results <- mr(RT_microbiome_dat, method_list=c("mr_ivw","mr_weighted_median","mr_weighted_mode",
                                                                  "mr_egger_regression"))
  
  # Outputting each MR result into results_list
  a <- cbind.data.frame(RT_microbiome_mr_results$exposure, RT_microbiome_mr_results$outcome,RT_microbiome_mr_results$nsnp,
                        RT_microbiome_mr_results$method,RT_microbiome_mr_results$b,RT_microbiome_mr_results$se,
                        RT_microbiome_mr_results$pval)
  name <- paste("reverseMR_",i,sep="")
  reverseMR_results_list_RT[[paste("reverseMR_",i,sep="")]] <- assign(name,a)
  rm(a,name)
  
  # Heterogeneity statistics
  RT_microbiome_het <- mr_heterogeneity(RT_microbiome_dat)
  b <- cbind.data.frame(RT_microbiome_het$exposure, RT_microbiome_het$outcome, RT_microbiome_het$method, 
                        RT_microbiome_het$Q_pval)
  name <- paste("reverseMR_het_",i,sep="")
  reverseMR_het_results_list_RT[[paste("reverseMR_",i,sep="")]] <- assign(name, b)
  rm(b,name)
  
  # Pleiotropy tests
  RT_microbiome_pleio <- mr_pleiotropy_test(RT_microbiome_dat)
  c <- cbind.data.frame(RT_microbiome_pleio$exposure, RT_microbiome_pleio$outcome, RT_microbiome_pleio$egger_intercept, 
                        RT_microbiome_pleio$se, RT_microbiome_pleio$pval)
  name <- paste("reverseMR_",i,sep="")
  reverseMR_pleio_results_list_RT[[paste("reverseMR_",i,sep="")]] <- assign(name, c)
  rm(c,name) 
  
  # Scatter plot
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_RT_",i,"_scatter.png", sep=""))
  print(mr_scatter_plot(RT_microbiome_mr_results, RT_microbiome_dat))
  dev.off()
  
  # Forest plot
  reverseMR_single <- mr_singlesnp(RT_microbiome_dat)
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_RT_",i,"_forest.png", sep=""))
  print(mr_forest_plot(reverseMR_single))
  dev.off()
  
  # Funnel plot
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_RT_",i,"_funnel.png", sep=""))
  print(mr_funnel_plot(reverseMR_single))
  dev.off()
  
  # Leave one out analysis
  reverseMR_loo <- mr_leaveoneout(RT_microbiome_dat)
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_RT_",i,"_loo.png", sep=""))
  print(mr_leaveoneout_plot(reverseMR_loo))
  dev.off()
  
  # Remove objects before next iteration of loop
  rm(location, outcome, outcome_restrict, outcome_dat, RT_microbiome_dat, RT_microbiome_mr_results,i)
  
}

#Part 3
all_outcomes_RT <- do.call(rbind, outcome_list_RT)
head(all_outcomes_RT)
dim(all_outcomes_RT)
all_outcomes_RT %>% filter(frequentist_add_pvalue < (0.05/nrow(RT_outcome_sig_formated)) )
write.csv(all_outcomes_RT, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR RT/ReverseMR_outcome_RT_results.csv")
all_reverseMR_results_RT <- do.call(rbind, reverseMR_results_list_RT)
rownames(all_reverseMR_results_RT) <- NULL
dim(all_reverseMR_results_RT)
write.csv(all_reverseMR_results_RT, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR RT/ReverseMR_RT_results.csv")
all_reverseMR_het_results_RT <- do.call(rbind, reverseMR_het_results_list_RT)
rownames(all_reverseMR_het_results_RT) <- NULL
dim(all_reverseMR_het_results_RT)
write.csv(all_reverseMR_het_results_RT, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR RT/ReverseMR_RT_het_results.csv")
all_reverseMR_pleio_results_RT <- do.call(rbind, reverseMR_pleio_results_list_RT)
rownames(all_reverseMR_pleio_results_RT) <- NULL
dim(all_reverseMR_pleio_results_RT)
write.csv(all_reverseMR_pleio_results_RT, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR RT/ReverseMR_RT_pleio_results.csv")

#Part 4
colnames(all_reverseMR_results_RT) <- c("exposure","outcome","nsnp","method","beta","se","pval")
head(all_reverseMR_results_RT)
fres <- all_reverseMR_results_RT[(all_reverseMR_results_RT$method=="Inverse variance weighted"),]
fres$lci <- fres$beta - (1.96*fres$se)
fres$uci <- fres$beta + (1.96*fres$se)
fres$sig <- fres$pval < 0.05/14
fres$category <-"<0.003571429"
fres$label <- fres$outcome
fres$observation <- 1:nrow(fres) 
head(fres)
ggplot(data=fres, aes(y=observation, x=beta, xmin=lci, xmax=uci, colour=method)) +
  geom_point() + 
  geom_errorbarh(height=.1) +
  scale_y_continuous(breaks=1:nrow(fres), labels=fres$label) +
  labs(title="Effect of reaction time on the gut microbiome", x="Beta", y = "Microbial trait (Hughes)") +
  geom_vline(xintercept=0, color="black", linetype="dashed", alpha=.5) +
  theme_classic()
ggsave("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR RT/forestplot_reverseMR_RT.png", width=7, height=8)
all_reverseMR_results_RT %>% filter(pval < (0.05/nrow(all_reverseMR_results_RT)))
all_reverseMR_results_RT %>% filter(pval == (min(pval)))
all_reverseMR_results_RT %>% filter(pval < (5e-08))

#### Clinical AD ####
#Part 1
rm(list=ls())
setwd("~/Documents/Gut microbiome and Cogitive Function/reverse MR/")
bugs_t <- c(list.files("~/Documents/Gut microbiome and Cogitive Function/reverse MR/Alz_SNPs_from_FGFP/"))
bugs <- str_replace_all(bugs_t, c(".txt"), "")[-11]
CAlz_sig_cpr <- as.data.frame(read_csv("CAlz_sig_cpr.csv")[c(2,5:11,14,15)]) %>% 
                                          rename ("CAlz_P" = 7, "CAlz_BP"=2)  %>% filter(CAlz_P < 0.00000005)
CAlz_sig_clumped <- as.data.frame(read_excel("Alzheimers sig results.xlsx", range = "A2:K34"))[c(3,4)] %>% 
                                  rename ("SNP" =1, "P"=2)
CAlz_outcome_sig_clumped <- merge(CAlz_sig_cpr,CAlz_sig_clumped, by.x = "CAlz_SNP", by.y="SNP")[c(10,1,9,2:6,8,11)] %>%
                                  rename("CAlz_P"=10)
CAlz_outcome_sig_clumped$CAlz_P <- as.numeric(str_replace_all(CAlz_outcome_sig_clumped$CAlz_P," × 10−","e-"))
CAlz_outcome_sig_clumped[,c(3,4,7:10)] <- lapply(CAlz_outcome_sig_clumped[,c(3,4,7:10)],as.numeric)
CAlz_outcome_sig_clumped[c(16),c(9)] <- (1-0.01)
CAlz_outcome_sig_clumped[c(17),c(9)] <- (1-0.153)
CAlz_outcome_sig_formated <- format_data(CAlz_outcome_sig_clumped, type = "exposure", snps = NULL,header = TRUE, snp_col = "CAlz_SNP",
                                       beta_col = "CAlz_BETA", se_col = "CAlz_SE", effect_allele_col = "CAlz_Effect_Allele", 
                                       other_allele_col = "CAlz_Other_Allele",  pval_col = "CAlz_P", eaf_col = "CAlz_EAF", 
                                       min_pval = 1e-200, chr_col = "chr_name", pos_col = "CAlz_BP", log_pval = FALSE)
CAlz_outcome_sig_formated$exposure <- "Clinical Alzheimers"
dim(CAlz_outcome_sig_formated)

#Part 2
outcome_list_CAlz <- list()
reverseMR_results_list_CAlz <- list()
reverseMR_het_results_list_CAlz <- list()
reverseMR_pleio_results_list_CAlz <- list()
for(i in bugs){
  
  # Read in outcome data
  location <- paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/Alz_SNPs_from_FGFP/", i, ".txt", sep = "")
  outcome <- read.table(location, sep="\t", header = T)  
  outcome$outcome <- i
  outcome$eaf = -9
  outcome$eaf <- ifelse((outcome$all_BB < outcome$all_AA), outcome$all_maf, (1-outcome$all_maf))
  outcome_restrict <- outcome[,c("rsid","snpid","chromosome","position","alleleA", "alleleB","frequentist_add_pvalue",
                                 "frequentist_add_beta_1","frequentist_add_se_1","outcome", "eaf")]
  assign(paste("out_",i,sep=""), outcome_restrict)
  outcome_list_CAlz[[i]] <- assign(i,outcome_restrict)
  
  # Format outcome data for analyses
  outcome_dat <- format_data(outcome_restrict, type = "outcome", snps = NULL, header = TRUE, snp_col = "rsid", 
                             phenotype_col = "outcome", beta_col = "frequentist_add_beta_1", 
                             se_col = "frequentist_add_se_1", effect_allele_col = "alleleB", other_allele_col = "alleleA",  
                             pval_col = "frequentist_add_pvalue", eaf_col = "eaf", min_pval = 1e-200, chr_col = "chromosome", 
                             pos_col = "position", log_pval = FALSE)
  
  # Harmonize between exposure and outcome data
  CAlz_microbiome_dat <- harmonise_data(CAlz_outcome_sig_formated, outcome_dat, action =2)
  
  # Run the MR analyses, heterogeneity statistics and pleiotropy tests
  CAlz_microbiome_mr_results <- mr(CAlz_microbiome_dat, method_list=c("mr_ivw","mr_weighted_median","mr_weighted_mode",
                                                                  "mr_egger_regression"))
  
  # Outputting each MR result into results_list
  a <- cbind.data.frame(CAlz_microbiome_mr_results$exposure, CAlz_microbiome_mr_results$outcome,CAlz_microbiome_mr_results$nsnp,
                        CAlz_microbiome_mr_results$method,CAlz_microbiome_mr_results$b,CAlz_microbiome_mr_results$se,
                        CAlz_microbiome_mr_results$pval)
  name <- paste("reverseMR_",i,sep="")
  reverseMR_results_list_CAlz[[paste("reverseMR_",i,sep="")]] <- assign(name,a)
  rm(a,name)
  
  # Heterogeneity statistics
  CAlz_microbiome_het <- mr_heterogeneity(CAlz_microbiome_dat)
  b <- cbind.data.frame(CAlz_microbiome_het$exposure, CAlz_microbiome_het$outcome, CAlz_microbiome_het$method, 
                        CAlz_microbiome_het$Q_pval)
  name <- paste("reverseMR_het_",i,sep="")
  reverseMR_het_results_list_CAlz[[paste("reverseMR_",i,sep="")]] <- assign(name, b)
  rm(b,name)
  
  # Pleiotropy tests
  CAlz_microbiome_pleio <- mr_pleiotropy_test(CAlz_microbiome_dat)
  c <- cbind.data.frame(CAlz_microbiome_pleio$exposure, CAlz_microbiome_pleio$outcome, CAlz_microbiome_pleio$egger_intercept, 
                        CAlz_microbiome_pleio$se, CAlz_microbiome_pleio$pval)
  name <- paste("reverseMR_",i,sep="")
  reverseMR_pleio_results_list_CAlz[[paste("reverseMR_",i,sep="")]] <- assign(name, c)
  rm(c,name) 
  
  # Scatter plot
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_CAlz_",i,"_scatter.png", sep=""))
  print(mr_scatter_plot(CAlz_microbiome_mr_results, CAlz_microbiome_dat))
  dev.off()
  
  # Forest plot
  reverseMR_single <- mr_singlesnp(CAlz_microbiome_dat)
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_CAlz_",i,"_forest.png", sep=""))
  print(mr_forest_plot(reverseMR_single))
  dev.off()
  
  # Funnel plot
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_CAlz_",i,"_funnel.png", sep=""))
  print(mr_funnel_plot(reverseMR_single))
  dev.off()
  
  # Leave one out analysis
  reverseMR_loo <- mr_leaveoneout(CAlz_microbiome_dat)
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_CAlz_",i,"_loo.png", sep=""))
  print(mr_leaveoneout_plot(reverseMR_loo))
  dev.off()
  
  # Remove objects before next iteration of loop
  rm(location, outcome, outcome_restrict, outcome_dat, CAlz_microbiome_dat, CAlz_microbiome_mr_results,i)
  
}

#Part 3
all_outcomes_CAlz <- do.call(rbind, outcome_list_CAlz)
head(all_outcomes_CAlz)
dim(all_outcomes_CAlz)
all_outcomes_CAlz %>% filter(frequentist_add_pvalue < (0.05/5) )
write.csv(all_outcomes_CAlz, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR CAlz/
          ReverseMR_outcome_CAlz_results.csv")
all_reverseMR_results_CAlz <- do.call(rbind, reverseMR_results_list_CAlz)
rownames(all_reverseMR_results_CAlz) <- NULL
dim(all_reverseMR_results_CAlz)
write.csv(all_reverseMR_results_CAlz, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/
          reverse MR CAlz/ReverseMR_CAlz_results.csv")
all_reverseMR_het_results_CAlz <- do.call(rbind, reverseMR_het_results_list_CAlz)
rownames(all_reverseMR_het_results_CAlz) <- NULL
dim(all_reverseMR_het_results_CAlz)
write.csv(all_reverseMR_het_results_CAlz, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/
          reverse MR CAlz/ReverseMR_CAlz_het_results.csv")
all_reverseMR_pleio_results_CAlz <- do.call(rbind, reverseMR_pleio_results_list_CAlz)
rownames(all_reverseMR_pleio_results_CAlz) <- NULL
dim(all_reverseMR_pleio_results_CAlz)
write.csv(all_reverseMR_pleio_results_CAlz, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/
          reverse MR CAlz/ReverseMR_CAlz_pleio_results.csv")

#Part 4
colnames(all_reverseMR_results_CAlz) <- c("exposure","outcome","nsnp","method","beta","se","pval")
head(all_reverseMR_results_CAlz)
fres <- all_reverseMR_results_CAlz[(all_reverseMR_results_CAlz$method=="Inverse variance weighted"),]
fres$lci <- fres$beta - (1.96*fres$se)
fres$uci <- fres$beta + (1.96*fres$se)
fres$sig <- fres$pval < 0.05/14
fres$category <-"<0.003571429"
fres$label <- fres$outcome
fres$observation <- 1:nrow(fres) 
head(fres)
ggplot(data=fres, aes(y=observation, x=beta, xmin=lci, xmax=uci, colour=method)) +
  geom_point() + 
  geom_errorbarh(height=.1) +
  scale_y_continuous(breaks=1:nrow(fres), labels=fres$label) +
  labs(title="Effect of Clinical Alzheimers on the gut microbiome", x="Beta", y = "Microbial trait (Hughes)") +
  geom_vline(xintercept=0, color="black", linetype="dashed", alpha=.5) +
  theme_classic()
ggsave("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR CAlz/
       forestplot_reverseMR_CAlz.png", width=7, height=8)
all_reverseMR_results_CAlz %>% filter(pval < (0.05/nrow(all_reverseMR_results_CAlz)))
all_reverseMR_results_CAlz %>% filter(pval == (min(pval)))
all_reverseMR_results_CAlz %>% filter(pval < (5e-08))
unique(all_reverseMR_results_CAlz$nsnp)

#### Alzheimer meta analysis ####
#Part 1
setwd("~/Documents/Gut microbiome and Cogitive Function/reverse MR/")
bugs_t <- c(list.files("~/Documents/Gut microbiome and Cogitive Function/reverse MR/Alz_SNPs_from_FGFP/"))
bugs <- str_replace_all(bugs_t, c(".txt"), "")[-11]
Alz_sig_cpr <- as.data.frame(read_csv("Alz_sig_cpr.csv"))[c(2:8,10,14:18)]
Alz_sig_clumped <- as.data.frame(read_excel("Alzheimers sig results.xlsx", range = "A2:K34"))[c(3,11)] %>% rename ("SNP" =1, "P"=2)
Alz_outcome_sig_clumped <- merge(Alz_sig_cpr[c(1:4,7,9:12)],Alz_sig_clumped, by="SNP") %>% 
                           rename("Alz_BP"=4,Alz_EAF=5, Alz_P=10)
Alz_outcome_sig_clumped$Alz_P <- as.numeric(str_replace_all(Alz_outcome_sig_clumped$Alz_P," × 10−","e-"))
Alz_outcome_sig_clumped[,c(2,4,5,8:10)] <- lapply(Alz_outcome_sig_clumped[,c(2,4,5,8:10)],as.numeric)
Alz_outcome_sig_formated <- format_data(Alz_outcome_sig_clumped, type = "exposure", snps = NULL,header = TRUE, snp_col = "SNP",
                                         beta_col = "Alz_BETA", se_col = "Alz_SE", effect_allele_col = "Alz_Effect_Allele", 
                                         other_allele_col = "Alz_Other_Allele",  pval_col = "Alz_P", eaf_col = "Alz_EAF", 
                                         min_pval = 1e-200, chr_col = "chr_name", pos_col = "Alz_BP", log_pval = FALSE)
Alz_outcome_sig_formated$exposure <- "Alzheimers meta analysis"
dim(Alz_outcome_sig_formated)

#Part 2
outcome_list_Alz <- list()
reverseMR_results_list_Alz <- list()
reverseMR_het_results_list_Alz <- list()
reverseMR_pleio_results_list_Alz <- list()
for(i in bugs){
  
  # Read in outcome data
  location <- paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/Alz_SNPs_from_FGFP/", i, ".txt", sep = "")
  outcome <- read.table(location, sep="\t", header = T)  
  outcome$outcome <- i
  outcome$eaf = -9
  outcome$eaf <- ifelse((outcome$all_BB < outcome$all_AA), outcome$all_maf, (1-outcome$all_maf))
  outcome_restrict <- outcome[,c("rsid","snpid","chromosome","position","alleleA", "alleleB","frequentist_add_pvalue",
                                 "frequentist_add_beta_1","frequentist_add_se_1","outcome", "eaf")]
  assign(paste("out_",i,sep=""), outcome_restrict)
  outcome_list_Alz[[i]] <- assign(i,outcome_restrict)
  
  # Format outcome data for analyses
  outcome_dat <- format_data(outcome_restrict, type = "outcome", snps = NULL, header = TRUE, snp_col = "rsid", 
                             phenotype_col = "outcome", beta_col = "frequentist_add_beta_1", 
                             se_col = "frequentist_add_se_1", effect_allele_col = "alleleB", other_allele_col = "alleleA",  
                             pval_col = "frequentist_add_pvalue", eaf_col = "eaf", min_pval = 1e-200, chr_col = "chromosome", 
                             pos_col = "position", log_pval = FALSE)
  
  # Harmonize between exposure and outcome data
  Alz_microbiome_dat <- harmonise_data(Alz_outcome_sig_formated, outcome_dat, action =2)
  
  # Run the MR analyses, heterogeneity statistics and pleiotropy tests
  Alz_microbiome_mr_results <- mr(Alz_microbiome_dat, method_list=c("mr_ivw","mr_weighted_median","mr_weighted_mode",
                                                                      "mr_egger_regression"))
  
  # Outputting each MR result into results_list
  a <- cbind.data.frame(Alz_microbiome_mr_results$exposure, Alz_microbiome_mr_results$outcome,Alz_microbiome_mr_results$nsnp,
                        Alz_microbiome_mr_results$method,Alz_microbiome_mr_results$b,Alz_microbiome_mr_results$se,
                        Alz_microbiome_mr_results$pval)
  name <- paste("reverseMR_",i,sep="")
  reverseMR_results_list_Alz[[paste("reverseMR_",i,sep="")]] <- assign(name,a)
  rm(a,name)
  
  # Heterogeneity statistics
  Alz_microbiome_het <- mr_heterogeneity(Alz_microbiome_dat)
  b <- cbind.data.frame(Alz_microbiome_het$exposure, Alz_microbiome_het$outcome, Alz_microbiome_het$method, 
                        Alz_microbiome_het$Q_pval)
  name <- paste("reverseMR_het_",i,sep="")
  reverseMR_het_results_list_Alz[[paste("reverseMR_",i,sep="")]] <- assign(name, b)
  rm(b,name)
  
  # Pleiotropy tests
  Alz_microbiome_pleio <- mr_pleiotropy_test(Alz_microbiome_dat)
  c <- cbind.data.frame(Alz_microbiome_pleio$exposure, Alz_microbiome_pleio$outcome, Alz_microbiome_pleio$egger_intercept, 
                        Alz_microbiome_pleio$se, Alz_microbiome_pleio$pval)
  name <- paste("reverseMR_",i,sep="")
  reverseMR_pleio_results_list_Alz[[paste("reverseMR_",i,sep="")]] <- assign(name, c)
  rm(c,name) 
  
  # Scatter plot
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_Alz_",i,"_scatter.png", sep=""))
  print(mr_scatter_plot(Alz_microbiome_mr_results, Alz_microbiome_dat))
  dev.off()
  
  # Forest plot
  reverseMR_single <- mr_singlesnp(Alz_microbiome_dat)
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_Alz_",i,"_forest.png", sep=""))
  print(mr_forest_plot(reverseMR_single))
  dev.off()
  
  # Funnel plot
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_Alz_",i,"_funnel.png", sep=""))
  print(mr_funnel_plot(reverseMR_single))
  dev.off()
  
  # Leave one out analysis
  reverseMR_loo <- mr_leaveoneout(Alz_microbiome_dat)
  png(paste("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverseMR_Alz_",i,"_loo.png", sep=""))
  print(mr_leaveoneout_plot(reverseMR_loo))
  dev.off()
  
  # Remove objects before next iteration of loop
  rm(location, outcome, outcome_restrict, outcome_dat, Alz_microbiome_dat, Alz_microbiome_mr_results,i)
  
}

#Part 3
all_outcomes_Alz <- do.call(rbind, outcome_list_Alz)
head(all_outcomes_Alz)
dim(all_outcomes_Alz)
all_outcomes_Alz %>% filter(frequentist_add_pvalue < (0.05/nrow(Alz_outcome_sig_formated)) )
write.csv(all_outcomes_Alz, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR Alz/ReverseMR_outcome_Alz_results.csv")
all_reverseMR_results_Alz <- do.call(rbind, reverseMR_results_list_Alz)
rownames(all_reverseMR_results_Alz) <- NULL
dim(all_reverseMR_results_Alz)
write.csv(all_reverseMR_results_Alz, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR Alz/ReverseMR_Alz_results.csv")
all_reverseMR_het_results_Alz <- do.call(rbind, reverseMR_het_results_list_Alz)
rownames(all_reverseMR_het_results_Alz) <- NULL
dim(all_reverseMR_het_results_Alz)
write.csv(all_reverseMR_het_results_Alz, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR Alz/ReverseMR_Alz_het_results.csv")
all_reverseMR_pleio_results_Alz <- do.call(rbind, reverseMR_pleio_results_list_Alz)
rownames(all_reverseMR_pleio_results_Alz) <- NULL
dim(all_reverseMR_pleio_results_Alz)
write.csv(all_reverseMR_pleio_results_Alz, "~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR Alz/ReverseMR_Alz_pleio_results.csv")

#Part 4
colnames(all_reverseMR_results_Alz) <- c("exposure","outcome","nsnp","method","beta","se","pval")
head(all_reverseMR_results_Alz)
fres <- all_reverseMR_results_Alz[(all_reverseMR_results_Alz$method=="Inverse variance weighted"),]
fres$lci <- fres$beta - (1.96*fres$se)
fres$uci <- fres$beta + (1.96*fres$se)
fres$sig <- fres$pval < 0.05/14
fres$category <-"<0.003571429"
fres$label <- fres$outcome
fres$observation <- 1:nrow(fres) 
head(fres)
ggplot(data=fres, aes(y=observation, x=beta, xmin=lci, xmax=uci, colour=method)) +
  geom_point() + 
  geom_errorbarh(height=.1) +
  scale_y_continuous(breaks=1:nrow(fres), labels=fres$label) +
  labs(title="Effect of Alzheimers meta analysis on the gut microbiome", x="Beta", y = "Microbial trait (Hughes)") +
  geom_vline(xintercept=0, color="black", linetype="dashed", alpha=.5) +
  theme_classic()
ggsave("~/Documents/Gut microbiome and Cogitive Function/reverse MR/reverse MR results/reverse MR Alz/forestplot_reverseMR_Alz.png", width=7, height=8)
all_reverseMR_results_Alz %>% filter(pval < (0.05/nrow(all_reverseMR_results_Alz)))
all_reverseMR_results_Alz %>% filter(pval == (min(pval)))
all_reverseMR_results_Alz %>% filter(pval < (5e-08))
unique(all_reverseMR_results_Alz$nsnp)

#### Summary ####

ReverseMR_RT_results <- read_csv("reverse MR/reverse MR results/reverse MR RT/ReverseMR_RT_results.csv")
ReverseMR_FI_results <- read_csv("reverse MR/reverse MR results/reverse MR FI/ReverseMR_FI_results.csv")
ReverseMR_CAlz_results <- read_csv("reverse MR/reverse MR results/reverse MR CAlz/ReverseMR_CAlz_results.csv")
ReverseMR_Alz_results <- read_csv("reverse MR/reverse MR results/reverse MR Alz/ReverseMR_Alz_results.csv")
ReverseMR <- rbind(as.data.frame(ReverseMR_FI_results[-c(1)]) %>% 
        rename("Outcome"=1,"Microbial Trait"=2,"Method"=4,"p-value"=7,"nsnp"=3,"beta"=5,"se"=6),
      as.data.frame(ReverseMR_RT_results[-c(1)]) %>% rename("Outcome"=1,"Microbial Trait"=2,"Method"=4,"p-value"=7,"nsnp"=3,"beta"=5,"se"=6),
      as.data.frame(ReverseMR_CAlz_results[-c(1)]) %>% rename("Outcome"=1,"Microbial Trait"=2,"Method"=4,"p-value"=7,"nsnp"=3,"beta"=5,"se"=6),
      as.data.frame(ReverseMR_Alz_results[-c(1)]) %>% rename("Outcome"=1,"Microbial Trait"=2,"Method"=4,"p-value"=7,"nsnp"=3,"beta"=5,"se"=6) )
ReverseMR$Outcome <- str_replace_all(ReverseMR$Outcome, "Clinical Alzheimers", "Clinical AD")
ReverseMR$Outcome <- str_replace_all(ReverseMR$Outcome, "Alzheimers meta analysis", "Proxy and Clinical AD")
ReverseMR$`Microbial Trait` <- str_replace_all(ReverseMR$`Microbial Trait`, "unclassified", "u")
ReverseMR$`Microbial Trait` <- str_replace_all(ReverseMR$`Microbial Trait`, "_HB", " (P/A)")
ReverseMR$`Microbial Trait` <- str_replace_all(ReverseMR$`Microbial Trait`, "_RNT", " (AB)")
ReverseMR$`Microbial Trait` <- str_replace_all(ReverseMR$`Microbial Trait`, "_", ". ")
ReverseMR_select <- (ReverseMR %>% filter(`Microbial Trait` == "G. Dialister (P/A)" | `Microbial Trait` == "G. u. P. Firmicutes (AB)" |
                                           `Microbial Trait` == "G. Parabacteroides (AB)" | `Microbial Trait` == "G. Ruminococcus (P/A)" |
                                           `Microbial Trait` == "G. u. F. Porphyromonadaceae (AB)"))[c(2,1,3:7)] %>% 
  arrange(`Microbial Trait`,Outcome,Method)
ReverseMR_select$`p-value` <- ReverseMR_select$`p-value` * length(unique(ReverseMR_select$`Microbial Trait`))
ReverseMR_select$`p-value` <- ifelse(ReverseMR_select$`p-value`>1,"1.00",ifelse(ReverseMR_select$`p-value`>0.01,
                                            format(round(ReverseMR_select$`p-value`,2),nsmall=2),
                                            format(round(ReverseMR_select$`p-value`,2),scientific = TRUE )) )
ReverseMR_select$beta <- ifelse(ReverseMR_select$beta > 0.01, format(round(ReverseMR_select$beta,2),nsmall=2),
                                ifelse(ReverseMR_select$beta < -0.01, format(round(ReverseMR_select$beta,2),nsmall=2),
                                       format(ReverseMR_select$beta,scientific=TRUE,digits = 3) ) )
ReverseMR_select$se <- ifelse(ReverseMR_select$se>0.01,format(round(ReverseMR_select$se,2),nsmall=2),
                              format(ReverseMR_select$beta,scientific = TRUE ))
ReverseMR_select
setwd("~/Documents/Gut microbiome and Cogitive Function/Paper Sept Version/")
write.csv(ReverseMR_select, "Sup Table 5.csv")


ReverseMR_select$beta <- ifelse(ReverseMR_select$beta > 0.01, format(round(ReverseMR_select$beta,2),nsmall=2),
                                ReverseMR_select$beta )
ifelse(ReverseMR_select$beta<0.01,
       ifelse(ReverseMR_select$beta>-0.01,format(round(ReverseMR_select$beta,2),nsmall=2),
              format(round(ReverseMR_select$beta,2),scientific = TRUE )),
       format(round(ReverseMR_select$beta,2),nsmall=2))