
#Lenient P value forwards MR with the five consistent microbes

library(dplyr)
library(ggplot2)
library(readr)
library(readxl)
library(tidyverse)

#### Step 1 ####
#(in terminal)

#Step 1a - Gut microbiome SNPs
#data comes from Hatcher et al. Table S14
(LenientP_Gut_SNPs <- data.frame(read_excel("LenientP_Gut_SNPs.xlsx")) %>%
   rename("SNP"=1,"Taxon"=2,"CHR"=3,"Effect_Allele"=5,"Other_Allele"=6,"Beta"=8,"SE"=9,"P"=10) %>%
   filter(Taxon == "G_Dialister (P/A)" | Taxon == "G_Parabacteroides (AB)" |Taxon == "G_Ruminococcus (P/A)" | 
            Taxon == "G_unclassified_F_Porphyromonadaceae (AB)" | Taxon == "G_unclassified_P_Firmicutes (AB)" ) )
colnames(LenientP_Gut_SNPs) <- paste("Gut", colnames(LenientP_Gut_SNPs), sep = "_")
dim(LenientP_Gut_SNPs)

#Step 1b - Jansen Alzheimers meta analysis (Proxy and Clinical)
Alzheimers <- read.table("./AD_sumstats_Jansenetal_2019sept.txt", sep="\t", header=T, colClasses = "character")
colnames(Alzheimers) <- paste("Alz", colnames(Alzheimers), sep = "_")
head(Alzheimers)
dim(Alzheimers)
merged <- merge(LenientP_Gut_SNPs,Alzheimers, by.x="Gut_SNP", by.y="Alz_SNP")
dim(merged) 
head(merged)
save(merged, file=paste0("Gut_Alz_LPT.Rdata"))

#Step 1c - UK Biobank  Fluid Intelligence
fluidintel <- read.table("./fluidintelligencescore_20016.txt", sep="\t", header=T, colClasses = "character")
head(fluidintel)
colnames(fluidintel) <- paste("FI", colnames(fluidintel), sep = "_")
head(fluidintel)
dim(fluidintel)
merged_FI <- merge(LenientP_Gut_SNPs,fluidintel, by.x="Gut_SNP", by.y="FI_SNP")
dim(merged_FI) 
head(merged_FI)
save(merged_FI, file=paste0("Gut_FI_LPT.Rdata"))

#Step 1d - Jansen Alzheimers clinical only
CAlzheimers <- read.table("./alzheimers_metaanalysis_revised_samplesize_inc.txt", sep="\t", header=T, colClasses = "character")
CAlzheimers <- as.data.frame(CAlzheimers) %>% rename("A"=1)
CAlzheimers <- as.data.frame(CAlzheimers %>% separate_wider_delim(A, " ", names = c("SNP", "CHR", "BP", "A1", "A2", "BETA",
                                                                                    "SE", "P", "EAF","samplesize_outcome", "ncontrol_outcome", "ncase_outcome")))
CAlzheimers$chr_pos <- paste0(CAlzheimers$CHR, ":", CAlzheimers$BP)
head(CAlzheimers)
dim(CAlzheimers)
colnames(CAlzheimers) <- paste("CAlz", colnames(CAlzheimers), sep = "_")
merged_CA <- merge(LenientP_Gut_SNPs %>% mutate(Gut_chr_pos = paste0(Gut_CHR, ":",Gut_BP)),CAlzheimers, by.x="Gut_chr_pos", by.y="CAlz_chr_pos")
dim(merged_CA) 
head(merged_CA)
save(merged_CA, file=paste0("Gut_CAlz_LPT.Rdata"))

#Step 1e - UK Biobank Reaction Time
RT <- read.table("./ukb-b-16287.txt", sep="\t", header=T, colClasses = "character")
colnames(RT) <- c("X1", "X2", "SNP", "A1", "A2", "X3","PASS", "AF", "ES", "X4")
colnames(RT) <- paste("RT", colnames(RT), sep = "_")
head(RT)
dim(RT)
merged_RT <- merge(LenientP_Gut_SNPs,RT, by.x="Gut_SNP", by.y="RT_SNP")
dim(merged_RT)
head(merged_RT)
save(merged_RT, file=paste0("Gut_RT_LPT.Rdata"))


#### Step 2 - Jansen Alzheimers ####
#(in local R)
setwd("~/Documents/Gut microbiome and Cogitive Function/")

#Part A
(LenientP_Gut_SNPs <- data.frame(read_excel("Lenient P value/LenientP_Gut_SNPs.xlsx")) %>%
    rename("SNP"=1,"Taxon"=2,"CHR"=3,"Effect_Allele"=5,"Other_Allele"=6,"Beta"=8,"SE"=9,"P"=10) %>%
    filter(Taxon == "G_Dialister (P/A)" | Taxon == "G_Parabacteroides (AB)" |Taxon == "G_Ruminococcus (P/A)" | 
             Taxon == "G_unclassified_F_Porphyromonadaceae (AB)" | Taxon == "G_unclassified_P_Firmicutes (AB)" ) )
colnames(LenientP_Gut_SNPs) <- paste("Gut", colnames(LenientP_Gut_SNPs), sep = "_")
dim(LenientP_Gut_SNPs)


#Part B
load("~/Documents/Gut microbiome and Cogitive Function/Lenient P value/Gut_Alz_LPT.Rdata")
colnames(merged)
merged <- merged %>% rename( "Alz_Effect_Allele" = "Alz_A1", "Alz_Other_Allele"="Alz_A2", "Alz_log_odds" = "Alz_BETA",
                             "Alz_allele_frequency" = "Alz_EAF", "Alz_log_odds_se" = "Alz_SE" )
merged$Alz_chr_pos <- paste0(merged$Alz_CHR, ":", merged$Alz_BP)
colnames(merged)
dim(merged)
table(duplicated(merged))
(palid_Alz <- rbind(subset(merged,Gut_Effect_Allele %in% "A" & Gut_Other_Allele %in% "T"),
                    subset(merged,Gut_Effect_Allele %in% "T" & Gut_Other_Allele %in% "A"),
                    subset(merged,Gut_Effect_Allele %in% "G" & Gut_Other_Allele %in% "C"),
                    subset(merged,Gut_Effect_Allele %in% "C" & Gut_Other_Allele %in% "G")) ) 
merged_GA <- merged %>% select("Gut_SNP","Gut_Taxon","Gut_Effect_Allele","Gut_Other_Allele","Gut_CHR", "Gut_BP",
                               "Gut_EAF","Gut_Beta","Gut_SE" ,"Gut_P","Gut_N",
                               "Alz_Effect_Allele", "Alz_Other_Allele", "Alz_CHR", "Alz_BP", "Alz_chr_pos",
                               "Alz_allele_frequency", "Alz_log_odds",  "Alz_log_odds_se","Alz_P", "Alz_Z", "Alz_Nsum", 
                               "Alz_Neff" )
merged_GA[,c(5:11,14,15,17:23)] <- lapply(merged_GA[,c(5:11,14,15,17:23)],as.numeric)
effect_diff <- which(merged_GA$Gut_Effect_Allele != merged_GA$Alz_Effect_Allele) 
merged_GA[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","Alz_Effect_Allele","Gut_Other_Allele","Alz_Other_Allele","Gut_EAF",
                        "Alz_allele_frequency")]
cor(merged_GA$Gut_EAF,merged_GA$Alz_allele_frequency) 
merged_GA$Alz_allele_frequency[effect_diff] <- 1-merged_GA$Alz_allele_frequency[effect_diff]
cor(merged_GA$Gut_EAF,merged_GA$Alz_allele_frequency) 
merged_GA$Alz_flip_log_odds <- merged_GA$Alz_log_odds
merged_GA$Alz_flip_log_odds[effect_diff] <- merged_GA$Alz_flip_log_odds[effect_diff]*(-1)
head(merged_GA)
dim(merged_GA)
merged_GA[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","Alz_Other_Allele", "Alz_log_odds", "Alz_flip_log_odds")]
merged_GA[-effect_diff,c("Gut_SNP", "Gut_Effect_Allele","Alz_Other_Allele", "Alz_log_odds", "Alz_flip_log_odds")]


#Part C
gp <- merged_GA$Gut_Beta
segp <- merged_GA$Gut_SE 
gd <- merged_GA$Alz_flip_log_odds 
segd <- merged_GA$Alz_log_odds_se 
wald_ratio <- gd/gp # log odds / Beta (effect size) 
Cov <- 0 
wald_ratio_se <- sqrt((segd^2/gp^2) + (gd^2/gp^4)*segp^2 - 2*(gd/gp^3)*Cov) 
z <- wald_ratio/wald_ratio_se 
p <- 2*pnorm(abs(z) ,lower.tail=F) 
wald_ratio_var <- wald_ratio_se^2 
weight <- 1/wald_ratio_var 
snps <- merged_GA$Gut_SNP 


#Part D
mr_R2 <- as.data.frame(cbind(merged_GA$Gut_SNP, wald_ratio, wald_ratio_se, p)) %>% rename("SNP"=1)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)],as.numeric)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)], round, 5)
(mr_R2 <- mr_R2 %>% mutate(bonferonni = mr_R2$p*nrow(mr_R2), sig = ifelse(bonferonni < 0.05, print(TRUE), print(FALSE))) %>%
    arrange(wald_ratio) )
mr_results <- data.frame(matrix(c(as.character(merged_GA$Gut_SNP), as.numeric(round(wald_ratio,3)), round(wald_ratio_se,3), 
                                  round(p,5)), nrow=length(merged_GA$Gut_SNP), ncol=4))
names(mr_results) <- c("SNP","log_odds","se","p")
(twosampleResults_Alz <- 
    merge(mr_results[order(mr_results$log_odds),],LenientP_Gut_SNPs[c(1,2)] %>% rename(SNP=1),by = "SNP") %>%
    mutate(bonferroni = as.numeric(p) * nrow(twosampleResults_Alz)) )
setwd("~/Documents/Gut microbiome and Cogitive Function/Lenient P value/")
write.csv(twosampleResults_Alz,"Gut_Alz_LPT_results.csv")
twosampleResults_Alz %>% filter(bonferroni < 0.05)

#### Step 3 - UK Biobank Fluid intelligence ####
#(in local R)
setwd("~/Documents/Gut microbiome and Cogitive Function/")

#Part A
(LenientP_Gut_SNPs <- data.frame(read_excel("Lenient P value/LenientP_Gut_SNPs.xlsx")) %>%
    rename("SNP"=1,"Taxon"=2,"CHR"=3,"Effect_Allele"=5,"Other_Allele"=6,"Beta"=8,"SE"=9,"P"=10) %>%
    filter(Taxon == "G_Dialister (P/A)" | Taxon == "G_Parabacteroides (AB)" |Taxon == "G_Ruminococcus (P/A)" | 
             Taxon == "G_unclassified_F_Porphyromonadaceae (AB)" | Taxon == "G_unclassified_P_Firmicutes (AB)" ) )
colnames(LenientP_Gut_SNPs) <- paste("Gut", colnames(LenientP_Gut_SNPs), sep = "_")
dim(LenientP_Gut_SNPs)


#Part B
load("~/Documents/Gut microbiome and Cogitive Function/Lenient P value/Gut_FI_LPT.Rdata")
merged_FI <- merged_FI %>% rename( "FI_Effect_Allele" = "FI_ALLELE1", "FI_Other_Allele"="FI_ALLELE0", "FI_log_odds" = "FI_BETA",
                                   "FI_allele_frequency" = "FI_A1FREQ", "FI_log_odds_se" = "FI_SE" )
merged_FI$FI_chr_pos <- paste0(merged_FI$FI_CHR, ":", merged_FI$FI_BP)
colnames(merged_FI)
dim(merged_FI)
rbind((subset(merged_FI,Gut_Effect_Allele %in% "A" & Gut_Other_Allele %in% "T")),
      (subset(merged_FI,Gut_Effect_Allele %in% "T" & Gut_Other_Allele %in% "A")),
      (subset(merged_FI,Gut_Effect_Allele %in% "G" & Gut_Other_Allele %in% "C")),
      (subset(merged_FI,Gut_Effect_Allele %in% "C" & Gut_Other_Allele %in% "G")) )
table(duplicated(merged_FI))
merged_GF <- merged_FI %>% select("Gut_SNP","Gut_Taxon","Gut_Effect_Allele","Gut_Other_Allele","Gut_CHR", "Gut_BP",
                                  "Gut_EAF","Gut_Beta","Gut_SE" ,"Gut_P","Gut_N",
                                  "FI_Effect_Allele", "FI_Other_Allele", "FI_CHR", "FI_BP", "FI_chr_pos",
                                  "FI_allele_frequency", "FI_log_odds",  "FI_log_odds_se")
merged_GF[,c(5:11,14,15,17:19)] <- lapply(merged_GF[,c(5:11,14,15,17:19)],as.numeric)
effect_diff <- which(merged_GF$Gut_Effect_Allele != merged_GF$FI_Effect_Allele) 
merged_GF[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","FI_Effect_Allele","Gut_Other_Allele","FI_Other_Allele","Gut_EAF",
                        "FI_allele_frequency")]
cor(merged_GF$Gut_EAF,merged_GF$FI_allele_frequency) #-0.9987105
merged_GF$FI_allele_frequency[effect_diff] <- 1-merged_GF$FI_allele_frequency[effect_diff]
cor(merged_GF$Gut_EAF,merged_GF$FI_allele_frequency) #0.9987105
merged_GF$FI_flip_log_odds <- merged_GF$FI_log_odds
merged_GF$FI_flip_log_odds[effect_diff] <- merged_GF$FI_flip_log_odds[effect_diff]*(-1)
head(merged_GF)
dim(merged_GF)
merged_GF[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","FI_Other_Allele", "FI_log_odds", "FI_flip_log_odds")]
merged_GF[-effect_diff,c("Gut_SNP", "Gut_Effect_Allele","FI_Other_Allele", "FI_log_odds", "FI_flip_log_odds")]


#Part C
gp <- merged_GF$Gut_Beta
segp <- merged_GF$Gut_SE 
gd <- merged_GF$FI_flip_log_odds 
segd <- merged_GF$FI_log_odds_se 
wald_ratio <- gd/gp # log odds / Beta (effect size) 
Cov <- 0 
wald_ratio_se <- sqrt((segd^2/gp^2) + (gd^2/gp^4)*segp^2 - 2*(gd/gp^3)*Cov) 
z <- wald_ratio/wald_ratio_se 
p <- 2*pnorm(abs(z) ,lower.tail=F) 
wald_ratio_var = wald_ratio_se^2 
weight <- 1/wald_ratio_var 
snps <- merged_GF$Gut_SNP 


#Part D
mr_R2 <- as.data.frame(cbind(merged_GF$Gut_SNP, wald_ratio, wald_ratio_se, p)) %>% rename("SNP"=1)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)],as.numeric)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)], round, 5)
(mr_R2 <- mr_R2 %>% mutate(bonferonni = mr_R2$p*nrow(mr_R2), sig = ifelse(bonferonni < 0.05, print(TRUE), print(FALSE))) %>%
    arrange(wald_ratio) )
mr_results <- data.frame(matrix(c(as.character(merged_GF$Gut_SNP), as.numeric(round(wald_ratio,3)), round(wald_ratio_se,3), 
                                  round(p,5)), nrow=length(merged_GF$Gut_SNP), ncol=4))
names(mr_results) <- c("SNP","log_odds","se","p")
(twosampleResults_FI <- merge(mr_results[order(mr_results$log_odds),],LenientP_Gut_SNPs[c(1,2)]%>%rename(SNP=1),by="SNP") %>%
    mutate(bonferroni = as.numeric(p) * nrow(twosampleResults_FI)) )
setwd("~/Documents/Gut microbiome and Cogitive Function/Lenient P value/")
write.csv(twosampleResults_FI,"Gut_FI_LPT_results.csv")

#### Step 4 - Jansen Alzheimers clinical only ####
#(in local R)
setwd("~/Documents/Gut microbiome and Cogitive Function/")

#Part A
(LenientP_Gut_SNPs <- data.frame(read_excel("Lenient P value/LenientP_Gut_SNPs.xlsx")) %>%
    rename("SNP"=1,"Taxon"=2,"CHR"=3,"Effect_Allele"=5,"Other_Allele"=6,"Beta"=8,"SE"=9,"P"=10) %>%
    filter(Taxon == "G_Dialister (P/A)" | Taxon == "G_Parabacteroides (AB)" |Taxon == "G_Ruminococcus (P/A)" | 
             Taxon == "G_unclassified_F_Porphyromonadaceae (AB)" | Taxon == "G_unclassified_P_Firmicutes (AB)" ) )
colnames(LenientP_Gut_SNPs) <- paste("Gut", colnames(LenientP_Gut_SNPs), sep = "_")
dim(LenientP_Gut_SNPs)


#Part B
load("~/Documents/Gut microbiome and Cogitive Function/Lenient P value/Gut_CAlz_LPT.Rdata")
colnames(merged_CA)
merged_CA <- merged_CA %>% rename( "CAlz_Effect_Allele" = "CAlz_A1", "CAlz_Other_Allele"="CAlz_A2", 
                                   "CAlz_log_odds" = "CAlz_BETA",
                                   "CAlz_allele_frequency" = "CAlz_EAF", "CAlz_log_odds_se" = "CAlz_SE" )
colnames(merged_CA)
rbind((subset(merged_CA,Gut_Effect_Allele %in% "A" & Gut_Other_Allele %in% "T")),
      (subset(merged_CA,Gut_Effect_Allele %in% "T" & Gut_Other_Allele %in% "A")),
      (subset(merged_CA,Gut_Effect_Allele %in% "G" & Gut_Other_Allele %in% "C")),
      (subset(merged_CA,Gut_Effect_Allele %in% "C" & Gut_Other_Allele %in% "G")) )
table(duplicated(merged_CA))
merged_CAG <- merged_CA %>% select("Gut_SNP","Gut_Taxon","Gut_Effect_Allele","Gut_Other_Allele","Gut_CHR",
                                   "Gut_BP", "Gut_EAF","Gut_Beta","Gut_SE" ,"Gut_P","Gut_N", 
                                   "CAlz_Effect_Allele", "CAlz_Other_Allele", "CAlz_CHR", "CAlz_BP", "Gut_chr_pos",
                                   "CAlz_allele_frequency", "CAlz_log_odds",  "CAlz_log_odds_se")
merged_CAG[,c(5:11,14,15,17:19)] <- lapply(merged_CAG[,c(5:11,14,15,17:19)],as.numeric)
effect_diff <- which(merged_CAG$Gut_Effect_Allele != merged_CAG$CAlz_Effect_Allele) 
merged_CAG[effect_diff,c("Gut_SNP","Gut_Effect_Allele","CAlz_Effect_Allele","Gut_Other_Allele","CAlz_Other_Allele","Gut_EAF",
                         "CAlz_allele_frequency")]
cor(merged_CAG$Gut_EAF,merged_CAG$CAlz_allele_frequency) #-0.9969584
merged_CAG$CAlz_allele_frequency[effect_diff] <- 1-merged_CAG$CAlz_allele_frequency[effect_diff]
cor(merged_CAG$Gut_EAF,merged_CAG$CAlz_allele_frequency) #0.9969584
merged_CAG$CAlz_flip_log_odds <- merged_CAG$CAlz_log_odds
merged_CAG$CAlz_flip_log_odds[effect_diff] <- merged_CAG$CAlz_flip_log_odds[effect_diff]*(-1)
head(merged_CAG)
dim(merged_CAG)
merged_CAG[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","CAlz_Other_Allele", "CAlz_log_odds", "CAlz_flip_log_odds")]
merged_CAG[-effect_diff,c("Gut_SNP", "Gut_Effect_Allele","CAlz_Other_Allele", "CAlz_log_odds", "CAlz_flip_log_odds")]


#Part C
gp <- merged_CAG$Gut_Beta
segp <- merged_CAG$Gut_SE 
gd <- merged_CAG$CAlz_flip_log_odds 
segd <- merged_CAG$CAlz_log_odds_se 
wald_ratio <- gd/gp # log odds / Beta (effect size) 
Cov <- 0 
wald_ratio_se <- sqrt((segd^2/gp^2) + (gd^2/gp^4)*segp^2 - 2*(gd/gp^3)*Cov) 
z <- wald_ratio/wald_ratio_se 
p <- 2*pnorm(abs(z) ,lower.tail=F) 
wald_ratio_var = wald_ratio_se^2 
weight <- 1/wald_ratio_var 
snps <- merged_CAG$Gut_SNP 


#Part D
mr_R2 <- as.data.frame(cbind(merged_CAG$Gut_SNP, wald_ratio, wald_ratio_se, p)) %>% rename("SNP"=1)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)],as.numeric)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)], round, 5)
(mr_R2 <- mr_R2 %>% mutate(bonferonni = mr_R2$p*nrow(mr_R2), sig = ifelse(bonferonni < 0.05, print(TRUE), print(FALSE))) %>%
    arrange(wald_ratio) )
mr_results <- data.frame(matrix(c(as.character(merged_CAG$Gut_SNP), as.numeric(round(wald_ratio,3)), round(wald_ratio_se,3),
                                  round(p,5)), nrow=length(merged_CAG$Gut_SNP), ncol=4))
names(mr_results) <- c("SNP","log_odds","se","p")
(twosampleResults_CAlz <- mr_results[order(mr_results$log_odds),])
twosampleResults_CAlz$direction <- ifelse(twosampleResults_CAlz$log_odds < 0, "Negative","Positive")
twosampleResults_CAlz$bonferonni <- as.numeric(twosampleResults_CAlz$p) * nrow(twosampleResults_CAlz)
twosampleResults_CAlz$sig <- ifelse(twosampleResults_CAlz$bonferonni < 0.05, "TRUE","FALSE")
twosampleResults_CAlz <- merge(twosampleResults_CAlz, LenientP_Gut_SNPs[c(1,2)] %>% rename(SNP=1), by ="SNP")
twosampleResults_CAlz
setwd("~/Documents/Gut microbiome and Cogitive Function/Lenient P value/")
write.csv(twosampleResults_CAlz,"Gut_CAlz_LPT_results.csv")
twosampleResults_CAlz %>% filter(bonferonni < 0.05)

#### Step 5 - UK Biobank Reaction Time ####
#(in local R)
setwd("~/Documents/Gut microbiome and Cogitive Function/")

#Part A
(LenientP_Gut_SNPs <- data.frame(read_excel("Lenient P value/LenientP_Gut_SNPs.xlsx")) %>%
    rename("SNP"=1,"Taxon"=2,"CHR"=3,"Effect_Allele"=5,"Other_Allele"=6,"Beta"=8,"SE"=9,"P"=10) %>%
    filter(Taxon == "G_Dialister (P/A)" | Taxon == "G_Parabacteroides (AB)" |Taxon == "G_Ruminococcus (P/A)" | 
             Taxon == "G_unclassified_F_Porphyromonadaceae (AB)" | Taxon == "G_unclassified_P_Firmicutes (AB)" ) )
colnames(LenientP_Gut_SNPs) <- paste("Gut", colnames(LenientP_Gut_SNPs), sep = "_")
dim(LenientP_Gut_SNPs)


#Part B
load("~/Documents/Gut microbiome and Cogitive Function/Lenient P value/Gut_RT_LPT.Rdata")
merged_RT <- merged_RT %>% rename("RT_CHR" ="RT_X1", "RT_BP" = "RT_X2", "RT_Other_Allele" = "RT_A1", 
                                  "RT_Effect_Allele" = "RT_A2")
colnames(merged_RT)
rbind((subset(merged_RT,Gut_Effect_Allele %in% "A" & Gut_Other_Allele %in% "T")),
      (subset(merged_RT,Gut_Effect_Allele %in% "T" & Gut_Other_Allele %in% "A")),
      (subset(merged_RT,Gut_Effect_Allele %in% "G" & Gut_Other_Allele %in% "C")),
      (subset(merged_RT,Gut_Effect_Allele %in% "C" & Gut_Other_Allele %in% "G")) )
table(duplicated(merged_RT))
merged_RTG <- merged_RT %>% select("Gut_Taxon","Gut_CHR", "Gut_BP", "Gut_SNP","Gut_Effect_Allele","Gut_Other_Allele", 
                                   "Gut_EAF", "Gut_Beta","Gut_SE" ,"Gut_P", "Gut_N",
                                   "RT_CHR", "RT_BP", "RT_Effect_Allele", "RT_Other_Allele", "RT_AF", "RT_X4")
merged_RTG <- merged_RTG %>% separate(RT_X4, c("RT_log_odds", "RT_log_odds_se", "RT_log10(P)", "RT_X4", "RT_X5"), sep = ":") %>% 
  separate(RT_AF, c("AF", "RT_allele_frequency"), sep = "=") %>% select(-c("AF", "RT_X5", "RT_X4")) %>%
  mutate(RT_chr_pos = paste0(RT_CHR, ":", RT_BP))
merged_RTG <- merged_RTG %>% select("Gut_SNP","Gut_Taxon","Gut_Effect_Allele","Gut_Other_Allele","Gut_CHR", "Gut_BP",
                                    "Gut_EAF","Gut_Beta","Gut_SE" ,"Gut_P","Gut_N",
                                    "RT_Effect_Allele", "RT_Other_Allele", "RT_CHR", "RT_BP", "RT_chr_pos",
                                    "RT_allele_frequency", "RT_log_odds",  "RT_log_odds_se", "RT_log10(P)")
merged_RTG[,c(5:11,14,15,17:20)] <- lapply(merged_RTG[,c(5:11,14,15,17:20)],as.numeric)
effect_diff <- which(merged_RTG$Gut_Effect_Allele != merged_RTG$RT_Effect_Allele) 
merged_RTG[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","RT_Effect_Allele","Gut_Other_Allele","RT_Other_Allele","Gut_EAF",
                         "RT_allele_frequency")]
cor(merged_RTG$Gut_EAF,merged_RTG$RT_allele_frequency) #0.9985711
merged_RTG$RT_allele_frequency[effect_diff] <- 1-merged_RTG$RT_allele_frequency[effect_diff]
cor(merged_RTG$Gut_EAF,merged_RTG$RT_allele_frequency) #0.9985711
merged_RTG$RT_flip_log_odds <- merged_RTG$RT_log_odds
merged_RTG$RT_flip_log_odds[effect_diff] <- merged_RTG$RT_flip_log_odds[effect_diff]*(-1)
head(merged_RTG)
dim(merged_RTG)
merged_RTG[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","RT_Other_Allele", "RT_log_odds", "RT_flip_log_odds")]
merged_RTG[-effect_diff,c("Gut_SNP", "Gut_Effect_Allele","RT_Other_Allele", "RT_log_odds", "RT_flip_log_odds")]


#Part C
gp <- merged_RTG$Gut_Beta
segp <- merged_RTG$Gut_SE 
gd <- merged_RTG$RT_flip_log_odds 
segd <- merged_RTG$RT_log_odds_se 
wald_ratio <- gd/gp # log odds / Beta (effect size) 
Cov <- 0 
wald_ratio_se <- sqrt((segd^2/gp^2) + (gd^2/gp^4)*segp^2 - 2*(gd/gp^3)*Cov) 
z <- wald_ratio/wald_ratio_se 
p <- 2*pnorm(abs(z) ,lower.tail=F) 
wald_ratio_var = wald_ratio_se^2 
weight <- 1/wald_ratio_var 
snps <- merged_RTG$Gut_SNP 


#Part D
mrR4 <- as.data.frame(cbind(merged_RTG$Gut_SNP, wald_ratio, wald_ratio_se, p)) %>% rename("SNP"=1)
mrR4[,c(2:4)] <- lapply(mrR4[,c(2:4)],as.numeric)
mrR4[,c(2:4)] <- lapply(mrR4[,c(2:4)], round, 5)
(mrR4 <- mrR4 %>% mutate(bonferonni = mrR4$p*nrow(mrR4), sig = ifelse(bonferonni < 0.05, print(TRUE), print(FALSE))) %>%
    arrange(wald_ratio) )
mr_results <- data.frame(matrix(c(as.character(merged_RTG$Gut_SNP), as.numeric(round(wald_ratio,3)), round(wald_ratio_se,3), 
                                  round(p,5)), nrow=length(merged_RTG$Gut_SNP), ncol=4))
names(mr_results) <- c("SNP","log_odds","se","p")
(twosampleResults_RT <- merge(mr_results[order(mr_results$log_odds),],LenientP_Gut_SNPs[c(1,2)]%>%rename(SNP=1),by="SNP") %>%
    mutate(bonferroni = as.numeric(p) * nrow(twosampleResults_RT)) ) 
setwd("~/Documents/Gut microbiome and Cogitive Function/Lenient P value/")
write.csv(twosampleResults_RT,"Gut_RT_LPT_results.csv")
twosampleResults_RT %>% filter(bonferroni < 0.05)

#### Step 6 - Combined #####

Lenient_P <- rbind(twosampleResults_Alz %>% mutate(data = "Alz") %>% rename(beta=2,se=3,p_b=6), 
                   twosampleResults_CAlz[c(1:4,8,6)] %>% mutate(data = "CAlz") %>% rename(beta=2,se=3,p_b=6), 
                   twosampleResults_FI %>% mutate(data = "FI") %>% rename(beta=2,se=3,p_b=6), 
                   twosampleResults_RT %>% mutate(data = "RT") %>% rename(beta=2,se=3,p_b=6) )
(Lenient_P_value <- (Lenient_P %>% mutate("Beta (SE)" = paste0(format(round(as.numeric(beta),2),nsmall=2)," (",
                                                               format(round(as.numeric(se),2),nsmall=2),")")) %>%
                       rename("Microbial Trait" = 5) )[c(5,1,6,7,8)])
Lenient_P_value$p_b <- ifelse(Lenient_P_value$p_b > 1, "1.00",
                              ifelse(Lenient_P_value$p_b < 0.01,format(Lenient_P_value$p_b, digits = 2, scientific = TRUE),
                                     format(round(Lenient_P_value$p_b,2),nsmall=2)))
Lenient_P_value$p_b <- as.numeric(Lenient_P_value$p_b)
Lenient_P_value$data <- str_replace_all(Lenient_P_value$data,"CAlz","Clinical AD")
Lenient_P_value$data <- str_replace_all(Lenient_P_value$data,"Alz","Proxy and Clinical AD")
Lenient_P_value$data <- str_replace_all(Lenient_P_value$data,"RT","Reaction Time")
Lenient_P_value$data <- str_replace_all(Lenient_P_value$data,"FI","Fluid Intelligence")
Lenient_P_value$`Microbial Trait` <- str_replace_all(Lenient_P_value$`Microbial Trait`,"_",". ")
Lenient_P_value$`Microbial Trait` <- str_replace_all(Lenient_P_value$`Microbial Trait`,"unclassified","u")
Lenient_P_value <- Lenient_P_value[c(1,2,4,5,3)] %>% rename("p-value"=5,"Outcome"=3) %>% arrange(`Microbial Trait`,SNP,Outcome)
Lenient_P_value
Lenient_P_value %>% filter(`p-value` < 0.05)
setwd("~/Documents/Gut microbiome and Cogitive Function/Paper Sept Version/")
write.csv(Lenient_P_value,"Sup Table 4.csv")
