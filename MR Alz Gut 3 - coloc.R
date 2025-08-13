# === coloc.R
## A script to be used for colocalization following MR analyses to investigate MTs
## where there is evidence of a causal effect with an outcome of interest

# === STEP 1 SET WORKING DIRECTORY 
setwd("~/Documents/Gut microbiome and Cogitive Function/")

# === STEP 2 LOAD PACKAGES
library(dplyr)
library(openxlsx)
library(readxl)
library(TwoSampleMR)
library(readr)
library(ggplot2)
library(coloc)
library(data.table)
library(stringr)
library(tidyverse)
library(RColorBrewer)

###### Firmicutes and Fluid Intelligence ######

# --- Step 1 ---

Firmicutes <- read.table("~/Documents/Gut microbiome and Cogitive Function/colocalisation_MR/colocalisation/G_unclassified_P_Firmicutes_RNT_rs11788336_plusminus_1e6.txt")
colnames(Firmicutes) <- Firmicutes[c(1),]
Firmicutes <- Firmicutes[-c(1),] %>% mutate(exposure = "Firmicutes", EAF = 1 - as.numeric(all_maf)) %>% 
  mutate(chr_pos = paste0(chromosome,":", position) )
head(Firmicutes)

# ---Step 2 ---

rm(type2,N2,outcome,outcome_coloc)
load("FI_outcome.RData")
type2 <- "quant"
N2 <- 149051
outcome <- FI_outcome %>% mutate ("FI_chr_pos" = paste0(FI_CHR, ":", FI_BP , "_", FI_Effect_Allele, "_", FI_Other_Allele) ) %>%
  mutate("FI_chr_bp"= paste0(FI_outcome$FI_CHR, ":", FI_outcome$FI_BP ) )
head(outcome)
#FI_chr_pos (chr:bp_EA_OA), FI_SNP (rsid), FI_chr_bp (chr:bp)
outcome_coloc <- format_data(outcome, type = "outcome", snps = NULL, header = TRUE,
                             snp_col = "FI_chr_pos", beta_col = "FI_BETA", se_col = "FI_SE", eaf_col = "FI_EAF",
                             effect_allele_col = "FI_Effect_Allele", other_allele_col = "FI_Other_Allele",
                             pval_col = "FI_P", chr_col = "FI_CHR", pos_col = "FI_BP" )

# --- Step 3 ---

rm(exposure, exposure_coloc)
exposure <- Firmicutes
head(exposure)
unique(exposure$chromosome)
unique(exposure$exposure)
exposure_coloc <- format_data(exposure,  type = "exposure", snps = NULL, header = TRUE,
                              snp_col = "snpid",
                              beta_col = "frequentist_add_beta_1",
                              se_col = "frequentist_add_se_1",
                              eaf_col = "EAF",
                              effect_allele_col = "alleleA",
                              other_allele_col = "alleleB",
                              pval_col = "frequentist_add_pvalue",
                              chr_col = "chromosome",
                              pos_col = "position")
dim(exposure_coloc)
unique(exposure_coloc$chr.exposure)
sum(is.na(exposure_coloc))
na.omit(exposure_coloc) -> exposure_coloc
dim(outcome_coloc)
unique(outcome_coloc$chr.outcome)

# --- Step 4 ---

(paste0("coloc_", unique(exposure$exposure), "_", unique(outcome$outcome)) )
rm(df, N1, type1, coloc)
df <- harmonise_data(exposure_dat = exposure_coloc, outcome_dat = outcome_coloc, action = 2)
head(df)
unique(df$chr.outcome)
dim(df)
sum(is.na(df))
sum(is.na(df %>% select(-c('samplesize.outcome')) ))
na.omit(df %>% select(-c('samplesize.outcome')) ) -> df
(N1<- mean(as.numeric(exposure$all_total) )) #D 2223 F 1904
type1 <- "quant"

#Get the MAF
for (j in 1:nrow(df)){
  if(df$eaf.exposure[j]>0.5){df$MAF1[j]=1-df$eaf.exposure[j]} else {df$MAF1[j]=df$eaf.exposure[j]}  
  if(df$eaf.outcome[j]>0.5){df$MAF2[j]=1-df$eaf.outcome[j]} else {df$MAF2[j]=df$eaf.outcome[j]}  
}
df$eaf.outcome[j]
df$eaf.exposure[j]

# --- Step 5 ---

coloc <- coloc.abf(dataset1=list(snp=df$SNP, beta=df$beta.exposure, 
                                 varbeta=df$se.exposure^2, MAF=df$MAF1, N=N1, type=type1),
                   dataset2=list(snp=df$SNP, beta=df$beta.outcome, 
                                 varbeta=df$se.outcome^2, MAF=df$MAF2, N=N2, type=type2),
                   p1=1e-04, p2=1e-04, p12=1e-05)
length(unique(as.data.frame(coloc$results)$snp))
length((as.data.frame(coloc$results)$snp))
coloc
str_replace_all(paste0("coloc_", unique(exposure$exposure), "_", unique(outcome$outcome)), " ", "")
save(coloc, file=paste0(str_replace_all(paste0("coloc_", unique(exposure$exposure), "_", 
                                               unique(outcome$outcome)), " ", ""),".Rdata"))

# --- Step 6 ---

(F_FI_coloc <- data.frame(
  Exposure = unique(exposure$exposure),
  Outcome = unique(outcome$outcome),
  NSNPs = coloc["summary"][[1]][1],
  H0 = coloc["summary"][[1]][2],
  H1 = coloc["summary"][[1]][3],
  H2 = coloc["summary"][[1]][4],
  H3 = coloc["summary"][[1]][5],
  H4 = coloc["summary"][[1]][6]) )
str_replace_all(paste0("coloc_", unique(exposure$exposure), "_", unique(outcome$outcome)), " ", "")
save(F_FI_coloc, file=paste0(str_replace_all(paste0("coloc_", unique(exposure$exposure), "_", 
                                                    unique(outcome$outcome)), " ", ""),".csv"))

###### Dialister and Clinical Alzheimers ######

# --- Step 1 A ---
Dialister <- read.table("G_Dialister_HB_rs7118902_plusminus_1e6-3.txt")
colnames(Dialister) <- Dialister[c(1),]
Dialister <- Dialister[-c(1),] %>% mutate(exposure = "Dialister" ,  EAF = 1 - as.numeric(all_maf),
                                          chr_pos = paste0(chromosome,":", position), 
                                          snpid =  paste0(chromosome,":", position, "_",alleleA, "_", alleleB))

# --- Step 1 B ---

rm(exposure, exposure_coloc)
exposure <- Dialister
head(exposure)
unique(exposure$chromosome)
unique(exposure$exposure)
#opt 1 = exposure snp_col = snpid (chr:bp_a_b) ; outcome snp_col = CAlz_chr_pos
#opt 2 = exposure snp_col = rsid ;               outcome snp_col = CAlz_SNP
exposure_coloc <- format_data(exposure,  type = "exposure", snps = NULL, header = TRUE,
                              snp_col = "snpid",
                              beta_col = "frequentist_add_beta_1",
                              se_col = "frequentist_add_se_1",
                              eaf_col = "EAF",
                              effect_allele_col = "alleleA",
                              other_allele_col = "alleleB",
                              pval_col = "frequentist_add_pvalue",
                              chr_col = "chromosome",
                              pos_col = "position")
dim(exposure_coloc)
unique(exposure_coloc$chr.exposure)
sum(is.na(exposure_coloc))
na.omit(exposure_coloc) -> exposure_coloc

# --- Step 2 ---

rm(Alzheimers,type2,N2,outcome,outcome_coloc)
load("CAlz_outcome.RData")
head(CAlz_outcome)
type2 <- "cc"
(mean(as.numeric(CAlz_outcome$CAlz_samplesize_outcome)))
N2 <- 79145
outcome <- CAlz_outcome %>% mutate(CAlz_snpid = paste0(CAlz_CHR,":", CAlz_BP, "_",CAlz_Effect_Allele, "_", CAlz_Other_Allele))
head(outcome)
#opt 1 = exposure snp_col = snpid (chr:bp_a_b) ; outcome snp_col = CAlz_snpid
#opt 2 = exposure snp_col = rsid ;               outcome snp_col = CAlz_SNP
outcome_coloc <- format_data(outcome, type = "outcome", snps = NULL, header = TRUE,
                             snp_col = "CAlz_snpid", beta_col = "CAlz_BETA", se_col = "CAlz_SE", eaf_col = "CAlz_EAF",
                             effect_allele_col = "CAlz_Effect_Allele", other_allele_col = "CAlz_Other_Allele",
                             pval_col = "CAlz_P", chr_col = "CAlz_CHR", pos_col = "CAlz_BP"  )
dim(outcome_coloc)
unique(outcome_coloc$chr.outcome)

# --- Step 3 ---

(paste0("coloc_", unique(exposure$exposure), "_", unique(outcome$outcome)) )
rm(df, N1, type1, coloc)
df <- harmonise_data(exposure_dat = exposure_coloc, outcome_dat = outcome_coloc, action = 2)
head(df)
unique(df$chr.outcome)
dim(df)
sum(is.na(df))
sum(is.na(df %>% select(-c('samplesize.outcome')) ))
na.omit(df %>% select(-c('samplesize.outcome')) ) -> df
(N1<- mean(as.numeric(exposure$all_total) )) #D 2223 F 1904
type1 <- "cc"

#Get the MAF
for (j in 1:nrow(df)){
  if(df$eaf.exposure[j]>0.5){df$MAF1[j]=1-df$eaf.exposure[j]} else {df$MAF1[j]=df$eaf.exposure[j]}  
  if(df$eaf.outcome[j]>0.5){df$MAF2[j]=1-df$eaf.outcome[j]} else {df$MAF2[j]=df$eaf.outcome[j]}  
}
df$eaf.outcome[j]
df$eaf.exposure[j]

# --- Step 4 ---

coloc <- coloc.abf(dataset1=list(snp=df$SNP, beta=df$beta.exposure, 
                                 varbeta=df$se.exposure^2, MAF=df$MAF1, N=N1, type=type1),
                   dataset2=list(snp=df$SNP, beta=df$beta.outcome, 
                                 varbeta=df$se.outcome^2, MAF=df$MAF2, N=N2, type=type2),
                   p1=1e-04, p2=1e-04, p12=1e-05)
length(unique(as.data.frame(coloc$results)$snp))
length((as.data.frame(coloc$results)$snp))
coloc

# --- Step 5 ---

(D_CA_coloc <- data.frame(
  Exposure = unique(exposure$exposure),
  Outcome = unique(outcome$outcome),
  NSNPs = coloc["summary"][[1]][1],
  H0 = coloc["summary"][[1]][2],
  H1 = coloc["summary"][[1]][3],
  H2 = coloc["summary"][[1]][4],
  H3 = coloc["summary"][[1]][5],
  H4 = coloc["summary"][[1]][6]) )
str_replace_all(paste0("coloc_", unique(exposure$exposure), "_", unique(outcome$outcome)), " ", "")
save(D_CA_coloc, file=paste0(str_replace_all(paste0("coloc_", unique(exposure$exposure), "_", 
                                                    unique(outcome$outcome)), " ", ""),".csv"))


###### Dialister and Alzheimers meta analysis ######


# --- Step 1 A ---
Dialister <- read.table("G_Dialister_HB_rs7118902_plusminus_1e6-3.txt")
colnames(Dialister) <- Dialister[c(1),]
Dialister <- Dialister[-c(1),] %>% mutate(exposure = "Dialister" ,  EAF = 1 - as.numeric(all_maf),
                                          chr_pos = paste0(chromosome,":", position), 
                                          snpid =  paste0(chromosome,":", position, "_",alleleA, "_", alleleB))

# --- Step 1 B ---

rm(exposure, exposure_coloc)
exposure <- Dialister
head(exposure)
unique(exposure$chromosome)
unique(exposure$exposure)
#opt 1 = exposure snp_col = snpid (chr:bp_a_b) ; outcome snp_col = CAlz_chr_pos
#opt 2 = exposure snp_col = rsid ;               outcome snp_col = CAlz_SNP
exposure_coloc <- format_data(exposure,  type = "exposure", snps = NULL, header = TRUE,
                              snp_col = "snpid",
                              beta_col = "frequentist_add_beta_1",
                              se_col = "frequentist_add_se_1",
                              eaf_col = "EAF",
                              effect_allele_col = "alleleA",
                              other_allele_col = "alleleB",
                              pval_col = "frequentist_add_pvalue",
                              chr_col = "chromosome",
                              pos_col = "position")
dim(exposure_coloc)
unique(exposure_coloc$chr.exposure)
sum(is.na(exposure_coloc))
na.omit(exposure_coloc) -> exposure_coloc

# --- Step 2 ---

#Alzheimer's meta
rm(Alzheimers,type2,N2,outcome,outcome_coloc)
load("Alz_outcome.RData")
head(Alz_outcome)
type2 <- "cc"
mean(as.numeric(Alz_outcome$Alz_Nsum)) 
N2 <- 455258
outcome <- Alz_outcome %>% mutate(Alz_snpid = paste0(Alz_CHR,":", Alz_BP, "_",Alz_Effect_Allele, "_", Alz_Other_Allele))
head(outcome)
#opt 1 = exposure snp_col = snpid ; outcome snp_col = Alz_snpid
#opt 2 = exposure snp_col = rsid  ; outcome snp_col = Alz_SNP
outcome_coloc <- format_data(outcome, type = "outcome", snps = NULL, header = TRUE,
                             snp_col = "Alz_snpid", beta_col = "Alz_BETA", se_col = "Alz_SE", eaf_col = "Alz_EAF", 
                             effect_allele_col = "Alz_Effect_Allele", other_allele_col = "Alz_Other_Allele", 
                             pval_col = "Alz_P", chr_col = "Alz_CHR", pos_col = "Alz_BP"  )
dim(outcome_coloc)
unique(outcome_coloc$chr.outcome)

# --- Step 3 ---

(paste0("coloc_", unique(exposure$exposure), "_", unique(outcome$outcome)) )
rm(df, N1, type1, coloc)
df <- harmonise_data(exposure_dat = exposure_coloc, outcome_dat = outcome_coloc, action = 2)
head(df)
unique(df$chr.outcome)
dim(df)
sum(is.na(df))
sum(is.na(df %>% select(-c('samplesize.outcome')) ))
na.omit(df %>% select(-c('samplesize.outcome')) ) -> df
(N1<- mean(as.numeric(exposure$all_total) )) #D 2223 F 1904
type1 <- "cc"

#Get the MAF
for (j in 1:nrow(df)){
  if(df$eaf.exposure[j]>0.5){df$MAF1[j]=1-df$eaf.exposure[j]} else {df$MAF1[j]=df$eaf.exposure[j]}  
  if(df$eaf.outcome[j]>0.5){df$MAF2[j]=1-df$eaf.outcome[j]} else {df$MAF2[j]=df$eaf.outcome[j]}  
}
df$eaf.outcome[j]
df$eaf.exposure[j]

# --- Step 4 ---

coloc <- coloc.abf(dataset1=list(snp=df$SNP, beta=df$beta.exposure, 
                                 varbeta=df$se.exposure^2, MAF=df$MAF1, N=N1, type=type1),
                   dataset2=list(snp=df$SNP, beta=df$beta.outcome, 
                                 varbeta=df$se.outcome^2, MAF=df$MAF2, N=N2, type=type2),
                   p1=1e-04, p2=1e-04, p12=1e-05)
length(unique(as.data.frame(coloc$results)$snp))
length((as.data.frame(coloc$results)$snp))
coloc
str_replace_all(paste0("coloc_", unique(exposure$exposure), "_", unique(outcome$outcome)), " ", "")

# --- Step 5 ---

(D_AM_coloc <- data.frame(
  Exposure = unique(exposure$exposure),
  Outcome = unique(outcome$outcome),
  NSNPs = coloc["summary"][[1]][1],
  H0 = coloc["summary"][[1]][2],
  H1 = coloc["summary"][[1]][3],
  H2 = coloc["summary"][[1]][4],
  H3 = coloc["summary"][[1]][5],
  H4 = coloc["summary"][[1]][6]) )
save(D_AM_coloc, file=paste0(str_replace_all(paste0("coloc_", unique(exposure$exposure), "_", 
                                               unique(outcome$outcome)), " ", ""),".csv"))


####### All #######

# === STEP 3.1 LOAD EXPOSURE DATA 

#Dialister <- read.table("evie_reverse_MR/colocalisation/G_Dialister_HB_rs7118902_plusminus_1e6-3.txt")
Dialister <- read.table("G_Dialister_HB_rs7118902_plusminus_1e6-3.txt")
colnames(Dialister) <- Dialister[c(1),]
Dialister <- Dialister[-c(1),] %>% mutate(exposure = "Dialister" ,  EAF = 1 - as.numeric(all_maf)) %>% 
                                   mutate(chr_pos = paste0(chromosome,":", position), 
                                          snpid =  paste0(chromosome,":", position, "_",alleleA, "_", alleleB))
head(Dialister)

#Firmicutes <- read.table("evie_reverse_MR/colocalisation/G_unclassified_P_Firmicutes_RNT_rs11788336_plusminus_1e6.txt")
Firmicutes <- read.table("G_unclassified_P_Firmicutes_RNT_rs11788336_plusminus_1e6.txt")
colnames(Firmicutes) <- Firmicutes[c(1),]
Firmicutes <- Firmicutes[-c(1),] %>% mutate(exposure = "Firmicutes", EAF = 1 - as.numeric(all_maf)) %>% 
                                     mutate(chr_pos = paste0(chromosome,":", position) )
head(Firmicutes)


# === STEP 3.2 LOAD OUTCOME DATA 

#Fluid Intelligence
rm(type2,N2,outcome,outcome_coloc)
load("FI_outcome.RData")
type2 <- "quant"
N2 <- 149051
outcome <- FI_outcome %>% mutate ("FI_chr_pos" = paste0(FI_CHR, ":", FI_BP , "_", FI_Effect_Allele, "_", FI_Other_Allele) ) %>%
                          mutate("FI_chr_bp"= paste0(FI_outcome$FI_CHR, ":", FI_outcome$FI_BP ) )
head(outcome)
#FI_chr_pos (chr:bp_EA_OA), FI_SNP (rsid), FI_chr_bp (chr:bp)
outcome_coloc <- format_data(outcome, type = "outcome", snps = NULL, header = TRUE,
                             snp_col = "FI_chr_pos", beta_col = "FI_BETA", se_col = "FI_SE", eaf_col = "FI_EAF",
                             effect_allele_col = "FI_Effect_Allele", other_allele_col = "FI_Other_Allele",
                             pval_col = "FI_P", chr_col = "FI_CHR", pos_col = "FI_BP" )


#Clinical Alzheimer's
rm(Alzheimers,type2,N2,outcome,outcome_coloc)
load("CAlz_outcome.RData")
head(CAlz_outcome)
type2 <- "cc"
(mean(as.numeric(CAlz_outcome$CAlz_samplesize_outcome)))
N2 <- 79145
outcome <- CAlz_outcome
head(outcome)
outcome_coloc <- format_data(outcome, type = "outcome", snps = NULL, header = TRUE,
                             snp_col = "CAlz_SNP", beta_col = "CAlz_BETA", se_col = "CAlz_SE", eaf_col = "CAlz_EAF",
                             effect_allele_col = "CAlz_Effect_Allele", other_allele_col = "CAlz_Other_Allele",
                             pval_col = "CAlz_P", chr_col = "CAlz_CHR", pos_col = "CAlz_BP"  )


#Alzheimer's meta
rm(Alzheimers,type2,N2,outcome,outcome_coloc)
load("Alz_outcome.RData")
head(Alz_outcome)
type2 <- "cc"
mean(as.numeric(Alz_outcome$Alz_Nsum)) 
N2 <- 455258
outcome <- Alz_outcome
outcome_coloc <- format_data(outcome, type = "outcome", snps = NULL, header = TRUE,
                             snp_col = "Alz_SNP", beta_col = "Alz_BETA", se_col = "Alz_SE", eaf_col = "Alz_EAF", 
                             effect_allele_col = "Alz_Effect_Allele", other_allele_col = "Alz_Other_Allele", 
                             pval_col = "Alz_P", chr_col = "Alz_CHR", pos_col = "Alz_BP"  )


# === STEP 4 FORMAT DATA
# if your columns are named differently you will need to manually edit this ===!

rm(exposure, exposure_coloc)
exposure <- Dialister
#exposure <- Firmicutes
head(exposure)

unique(exposure$chromosome)
unique(exposure$exposure)

#CAlz_chr_pos / CAlz_SNP
#chr_pos / rsid / snpid
exposure_coloc <- format_data(exposure,  type = "exposure", snps = NULL, header = TRUE,
                              snp_col = "snpid",
                              beta_col = "frequentist_add_beta_1",
                              se_col = "frequentist_add_se_1",
                              eaf_col = "EAF",
                              effect_allele_col = "alleleA",
                              other_allele_col = "alleleB",
                              pval_col = "frequentist_add_pvalue",
                              chr_col = "chromosome",
                              pos_col = "position")
dim(exposure_coloc)
unique(exposure_coloc$chr.exposure)
sum(is.na(exposure_coloc))
na.omit(exposure_coloc) -> exposure_coloc

dim(outcome_coloc)
unique(outcome_coloc$chr.outcome)

# === STEP 5 DATA PREP
# exposure and outcome data needs to be harmonised and then EAF converted to MAF 
## harmonise data 
(paste0("coloc_", unique(exposure$exposure), "_", unique(outcome$outcome)) )
rm(df, N1, type1, coloc)
df <- harmonise_data(exposure_dat = exposure_coloc, outcome_dat = outcome_coloc, action = 2)

head(df)
unique(df$chr.outcome)
dim(df)
sum(is.na(df))
sum(is.na(df %>% select(-c('samplesize.outcome')) ))
na.omit(df %>% select(-c('samplesize.outcome')) ) -> df

#Get the MAF
for (j in 1:nrow(df)){
  if(df$eaf.exposure[j]>0.5){df$MAF1[j]=1-df$eaf.exposure[j]} else {df$MAF1[j]=df$eaf.exposure[j]}  
  if(df$eaf.outcome[j]>0.5){df$MAF2[j]=1-df$eaf.outcome[j]} else {df$MAF2[j]=df$eaf.outcome[j]}  
}
df$eaf.outcome[j]
df$eaf.exposure[j]

#Need to edit and update Ns to match your studies 
# Add sample size for two studies

(N1<- mean(as.numeric(exposure$all_total) )) #D 2223 F 1904

# Need to edit data type - quantitative traits labelled "quant" and case/controls "cc" 

type1 <- "cc"

# === STEP 6 PERFORM COLOC 
# note that code assumes you have provided standard error and then squares this to get the variance
# if variance has been provided this will need to be edited manually ===!

coloc <- coloc.abf(dataset1=list(snp=df$SNP, beta=df$beta.exposure, 
                                 varbeta=df$se.exposure^2, MAF=df$MAF1, N=N1, type=type1),
                   dataset2=list(snp=df$SNP, beta=df$beta.outcome, 
                                 varbeta=df$se.outcome^2, MAF=df$MAF2, N=N2, type=type2),
                   p1=1e-04, p2=1e-04, p12=1e-05)
length(unique(as.data.frame(coloc$results)$snp))
length((as.data.frame(coloc$results)$snp))
coloc
str_replace_all(paste0("coloc_", unique(exposure$exposure), "_", unique(outcome$outcome)), " ", "")

save(coloc, file=paste0(str_replace_all(paste0("coloc_", unique(exposure$exposure), "_", 
                                                              unique(outcome$outcome)), " ", ""),"1.Rdata"))

# === STEP 7 OUTPUT RESULTS  
# make table 
# need to edit exposure_name and outcome_name to your exposure/outcome of interest ==!
#load("coloc_results.Rdata")
#table <- 
  data.frame(
  Exposure = unique(exposure$exposure),
  Outcome = unique(outcome$outcome),
  NSNPs = coloc["summary"][[1]][1],
  H0 = coloc["summary"][[1]][2],
  H1 = coloc["summary"][[1]][3],
  H2 = coloc["summary"][[1]][4],
  H3 = coloc["summary"][[1]][5],
  H4 = coloc["summary"][[1]][6]) 

(table <- unique( rbind(table, 
  data.frame(
  Exposure = unique(exposure$exposure),
  Outcome = unique(outcome$outcome),
  NSNPs = coloc["summary"][[1]][1],
  H0 = coloc["summary"][[1]][2],
  H1 = coloc["summary"][[1]][3],
  H2 = coloc["summary"][[1]][4],
  H3 = coloc["summary"][[1]][5],
  H4 = coloc["summary"][[1]][6]) )) )
save(table, file=paste0("coloc_results.Rdata"))

# save table 
write.csv(table %>% arrange(Outcome), "coloc_results.csv", 
          col.names = TRUE, row.names = FALSE, 
          sep = "\t", quote = TRUE)



#H0 low, h1 h2 test same thing diff traits is causal variant assos with our micro trait so high, h1 should be higher than h2
#H3 causal variant in regon but diff region e.g. LD , H4 bigger H3, H4>0.8


coloc_results <- data.frame(coloc_results)
coloc_results[c(3:8)] <- as.numeric(coloc_results[c(3:8)])

for (j in 1:nrow(coloc_results)){
  if(coloc_results$H1[j]>coloc_results$H2[j]){coloc_results$H1H2[j]="Y"} else {coloc_results$H1H2[j]="N"} 
  if(coloc_results$H4[j]>coloc_results$H3[j]){coloc_results$H4H3[j]="Y"} else {coloc_results$H4H3[j]="N"} 
}
coloc_results %>% filter(H4H3 == "Y") %>% filter(H1H2 == "Y")


###### Other ######

#RNT = AB
#HB = P/A

#Parabacteroides <- read.table("evie_reverse_MR/colocalisation/G_Parabacteroides_RNT_rs13207588_plusminus_1e6-1.txt")
Parabacteroides <- read.table("G_Parabacteroides_RNT_rs13207588_plusminus_1e6-1.txt")
colnames(Parabacteroides) <- Parabacteroides[c(1),]
Parabacteroides <- Parabacteroides[-c(1),] %>% mutate(exposure = "Parabacteroides",  EAF = 1 - as.numeric(all_maf) )
#Ruminococcus <- read.table("evie_reverse_MR/colocalisation/G_Ruminococcus_HB_rs150018970_plusminus_1e6.txt")
Ruminococcus <- read.table("G_Ruminococcus_HB_rs150018970_plusminus_1e6.txt")
colnames(Ruminococcus) <- Ruminococcus[c(1),]
Ruminococcus <- Ruminococcus[-c(1),] %>% mutate(exposure = "Ruminococcus", EAF = 1 - as.numeric(all_maf))
#Porphyromonadaceae <- read.table("evie_reverse_MR/colocalisation/G_unclassified_F_Porphyromonadaceae_RNT_rs35980751_plusminus_1e6.txt")
Porphyromonadaceae <- read.table("G_unclassified_F_Porphyromonadaceae_RNT_rs35980751_plusminus_1e6.txt")
colnames(Porphyromonadaceae) <- Porphyromonadaceae[c(1),]
Porphyromonadaceae <- Porphyromonadaceae[-c(1),] %>% mutate(exposure = "Porphyromonadaceae", EAF = 1 - as.numeric(all_maf))

#Reaction Time
RT <- read.table("./ukb-b-16287.txt", sep="\t", header=T, colClasses = "character")
colnames(RT) <- c("CHR", "BP", "SNP", "Effect_Allele", "Other_Allele", "X3","PASS", "AF", "ES", "X4")
colnames(RT) <- paste("RT", colnames(RT), sep = "_")
RT_outcome <- RT %>% select("RT_CHR", "RT_BP", "RT_SNP", "RT_Effect_Allele", "RT_Other_Allele", "RT_X4") 
RT_outcome <- RT_outcome %>%  separate(RT_X4, c("RT_BETA", "RT_SE", "RT_log10P", "RT_EAF", "RT_X5"), sep = ":") 
RT_outcome <- RT_outcome %>%  select("RT_CHR", "RT_BP", "RT_SNP", "RT_Effect_Allele", "RT_Other_Allele", "RT_BETA", "RT_SE", 
                                     "RT_log10P", "RT_EAF")  %>%  mutate(outcome = "Reaction Time")
class(RT_outcome$RT_log10P)
RT_outcome$RT_P <- 10^-as.numeric(RT_outcome$RT_log10P) 
save(RT_outcome, file=paste0("RT_outcome.RData"))
load("RT_outcome.RData")
head(RT_outcome)
type2 <- "quant"
N2<- 459523
outcome <- RT_outcome
#496753
#454,157 to 459,523
outcome_coloc <- format_data(outcome, type = "outcome", snps = NULL, header = TRUE,
                             snp_col = "RT_SNP", beta_col = "RT_BETA", se_col = "RT_SE", eaf_col = "RT_EAF",
                             effect_allele_col = "RT_Effect_Allele", other_allele_col = "RT_Other_Allele",
                             pval_col = "RT_P", chr_col = "RT_CHR", pos_col = "RT_BP" )


#Importing FI
fluidintel <- read.table("./fluidintelligencescore_20016.txt", sep="\t", header=T, colClasses = "character")
colnames(fluidintel) <- paste("FI", colnames(fluidintel), sep = "_")
FI_outcome <- fluidintel %>% select("FI_SNP", "FI_CHR", "FI_BP", "FI_ALLELE1", "FI_ALLELE0","FI_A1FREQ", "FI_P_LINREG",
                                    "FI_BETA","FI_SE") %>% 
  mutate(outcome = "Fluid Intelligence") %>% 
  rename("FI_Effect_Allele" = "FI_ALLELE1", "FI_Other_Allele"="FI_ALLELE0", "FI_EAF" = "FI_A1FREQ")
save(FI_outcome, file=paste0("FI_outcome.RData"))


#Importing CAlz
Alzheimers <- read.table("./alzheimers_metaanalysis_revised_samplesize_inc.txt", sep="\t", header=T, colClasses = "character")
Alzheimers <- as.data.frame(Alzheimers) %>% rename("A"=1)
Alzheimers <- as.data.frame(Alzheimers %>% separate_wider_delim(A, " ", names = c("SNP", "CHR", "BP", "Effect_Allele", 
                                                                                  "Other_Allele", "BETA", "SE", "P", "EAF","samplesize_outcome",
                                                                                  "ncontrol_outcome", "ncase_outcome")))
Alzheimers$chr_pos <- paste0(Alzheimers$CHR, ":", Alzheimers$BP)
colnames(Alzheimers) <- paste("CAlz", colnames(Alzheimers), sep = "_")
CAlz_outcome <- Alzheimers %>% select("CAlz_SNP", "CAlz_chr_pos", "CAlz_CHR", "CAlz_BP", "CAlz_Effect_Allele", "CAlz_Other_Allele", 
                                      "CAlz_BETA", "CAlz_SE","CAlz_P", "CAlz_EAF", "CAlz_samplesize_outcome") %>% 
  mutate(outcome = "Clinical Alzheimers")
save(CAlz_outcome, file=paste0("CAlz_outcome.RData"))

###### In R ######

load("~/Documents/Gut microbiome and Cogitive Function/colocalisation_MR/colocalisation/coloc_Dialister_ClinicalAlzheimers.Rdata") 
(D_CA_coloc <- data.frame(
  Exposure = "Dialister",
  Outcome =  "Clinical AD",
  NSNPs = coloc["summary"][[1]][1],
  H0 = coloc["summary"][[1]][2],
  H1 = coloc["summary"][[1]][3],
  H2 = coloc["summary"][[1]][4],
  H3 = coloc["summary"][[1]][5],
  H4 = coloc["summary"][[1]][6]) )

load("~/Documents/Gut microbiome and Cogitive Function/colocalisation_MR/colocalisation/coloc_Firmicutes_FluidIntelligence1.Rdata")
(F_FI_coloc <- data.frame(
  Exposure = "Firmicutes",
  Outcome =  "Fluid Intelligence",
  NSNPs = coloc["summary"][[1]][1],
  H0 = coloc["summary"][[1]][2],
  H1 = coloc["summary"][[1]][3],
  H2 = coloc["summary"][[1]][4],
  H3 = coloc["summary"][[1]][5],
  H4 = coloc["summary"][[1]][6]) )
