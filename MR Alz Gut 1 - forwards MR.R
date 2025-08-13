library(metafor)
library(plyr) 
library(meta) 
library(rmeta) 

library(dplyr)
library(ggplot2)
library(readr)
library(readxl)
library(tidyverse)


#### Jansen Alzheimers meta analysis #####
#Part 1
setwd("~/Documents/Gut microbiome and Cogitive Function/")
MR_snps <- read_excel("MR genes.xls")
(MR_snps <- as.data.frame(MR_snps) %>% mutate(P = format(P, scientific = FALSE))  )
MR_snps[,c(7:16)] <- lapply(MR_snps[,c(7:16)],as.numeric)
dim(MR_snps)
colnames(MR_snps)
length(which(MR_snps$P<=5E-8)) 
summary(MR_snps$P)
colnames(MR_snps) <- paste("Gut", colnames(MR_snps), sep = "_")
head(MR_snps)

#Part 2
Alzheimers <- read.table("./AD_sumstats_Jansenetal_2019sept.txt", sep="\t", header=T, colClasses = "character")
colnames(Alzheimers) <- paste("Alz", colnames(Alzheimers), sep = "_")
head(Alzheimers)
dim(Alzheimers)
merged <- merge(MR_snps,Alzheimers, by.x="Gut_SNP", by.y="Alz_SNP")
dim(merged) 
head(merged)
save(merged, file=paste0("Gut_Alz.Rdata"))

#Part 3
load("~/Documents/Gut microbiome and Cogitive Function/Jansen Alzheimers/Gut_Alz.Rdata")
colnames(merged)
merged <- merged %>% rename( "Alz_Effect_Allele" = "Alz_A1", "Alz_Other_Allele"="Alz_A2", "Alz_log_odds" = "Alz_BETA",
                             "Alz_allele_frequency" = "Alz_EAF", "Alz_log_odds_se" = "Alz_SE" ,
                             "Gut_Effect_Allele" = "Gut_Other Allele", "Gut_Other_Allele" = "Gut_Effect Allele")
merged$Alz_chr_pos <- paste0(merged$Alz_CHR, ":", merged$Alz_BP)
colnames(merged)
dim(merged)
dim(subset(merged,Gut_Effect_Allele %in% "A" & Gut_Other_Allele %in% "T"))
dim(subset(merged,Gut_Effect_Allele %in% "T" & Gut_Other_Allele %in% "A"))
dim(subset(merged,Gut_Effect_Allele %in% "G" & Gut_Other_Allele %in% "C"))
dim(subset(merged,Gut_Effect_Allele %in% "C" & Gut_Other_Allele %in% "G"))
table(duplicated(merged))
merged_GA <- merged %>% select("Gut_SNP","Gut_Taxon","Gut_Model","Gut_Effect_Allele","Gut_Other_Allele","Gut_CHR", "Gut_BP",
                               "Gut_EAF","Gut_Beta","Gut_SE" ,"Gut_P","Gut_N",
                               "Alz_Effect_Allele", "Alz_Other_Allele", "Alz_CHR", "Alz_BP", "Alz_chr_pos",
                               "Alz_allele_frequency", "Alz_log_odds",  "Alz_log_odds_se","Alz_P", "Alz_Z", "Alz_Nsum", 
                               "Alz_Neff" )
merged_GA[,c(6:12,15,16,18:24)] <- lapply(merged_GA[,c(6:12,15,16,18:24)],as.numeric)
effect_diff <- which(merged_GA$Gut_Effect_Allele != merged_GA$Alz_Effect_Allele) 
merged_GA[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","Alz_Effect_Allele","Gut_Other_Allele","Alz_Other_Allele","Gut_EAF",
                        "Alz_allele_frequency")]
cor(merged_GA$Gut_EAF,merged_GA$Alz_allele_frequency) #0.5346525
merged_GA$Alz_allele_frequency[effect_diff] <- 1-merged_GA$Alz_allele_frequency[effect_diff]
cor(merged_GA$Gut_EAF,merged_GA$Alz_allele_frequency) #0.9917806

merged_GA$Alz_flip_log_odds <- merged_GA$Alz_log_odds
merged_GA$Alz_flip_log_odds[effect_diff] <- merged_GA$Alz_flip_log_odds[effect_diff]*(-1)
head(merged_GA)
dim(merged_GA)
merged_GA[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","Alz_Other_Allele", "Alz_log_odds", "Alz_flip_log_odds")]
merged_GA[-effect_diff,c("Gut_SNP", "Gut_Effect_Allele","Alz_Other_Allele", "Alz_log_odds", "Alz_flip_log_odds")]


#Part 4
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
library(metafor)
library(plyr) 
library(meta) 
library(rmeta) 
meta_results <- metagen(wald_ratio,wald_ratio_se,comb.fixed=T,sm="OR") 
meta_results
detach("package:meta", unload = TRUE)
detach("package:plyr", unload = TRUE)
detach("package:rmeta", unload = TRUE)
detach("package:metafor", unload = TRUE)

mr_R2 <- as.data.frame(cbind(merged_GA$Gut_SNP, wald_ratio, wald_ratio_se, p)) %>% rename("SNP"=1)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)],as.numeric)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)], round, 5)
(mr_R2 <- mr_R2 %>% mutate(bonferonni = mr_R2$p*nrow(mr_R2), sig = ifelse(bonferonni < 0.05, print(TRUE), print(FALSE))) %>%
                    arrange(wald_ratio) )

mr_results <- data.frame(matrix(c(as.character(merged_GA$Gut_SNP), as.numeric(round(wald_ratio,3)), round(wald_ratio_se,3), 
                                  round(p,5)), nrow=length(merged_GA$Gut_SNP), ncol=4))
names(mr_results) <- c("SNP","log_odds","se","p")
(twosampleResults_Alz <- mr_results[order(mr_results$log_odds),])
setwd("~/Documents/Gut microbiome and Cogitive Function/Jansen Alzheimers/")
write.csv(twosampleResults_Alz,"R_twosample_results_Gut_Alz.csv")

library(metafor)
library(plyr) 
library(meta) 
library(rmeta) 
effect <- (as.numeric(c(wald_ratio[order(wald_ratio)],meta_results$TE.fixed,log(1.23)))[c(1:14)]) 
se <- c(wald_ratio_se[order(wald_ratio)],meta_results$seTE.fixed,(log(1.29)-log(1.17))/(1.96*2))[c(1:14)] 
snps_ow <- c(as.character(merged_GA$Gut_Taxon)[order(wald_ratio)]) 
data.frame(cbind(snps_ow,effect,se))
png("./R_Gut_Alz_names_forestplot.png")
metaplot(effect,se,labels=snps_ow,conf.level=0.95,logeffect=T,nn=0.1,boxsize=0.4, xlab="Odds ratio & 95% confidence interval",
         ylab="SNP",cex=0.7, colors=meta.colors(box=c(ifelse(mr_R2$bonferonni < 0.05, print("turquoise"), print("black")) ), 
                                                lines="gray", summary="black",
                                                 zero="lightgray", mirror="lightblue", text="black",
                                                 axes="black",background="white"), main = "Jansen Alzheimers (Alz) SNPs")
dev.off()
detach("package:meta", unload = TRUE)
detach("package:plyr", unload = TRUE)
detach("package:rmeta", unload = TRUE)
detach("package:metafor", unload = TRUE)


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#### UK Biobank Fluid intelligence ####

library(metafor)
library(plyr) 
library(meta) 
library(rmeta) 

#Part 1 - terminal & R
setwd("~/Documents/Gut microbiome and Cogitive Function/")
MR_snps <- read_excel("MR genes.xls")
(MR_snps <- as.data.frame(MR_snps) %>% mutate(P = format(P, scientific = FALSE))  )
MR_snps[,c(7:16)] <- lapply(MR_snps[,c(7:16)],as.numeric)
dim(MR_snps)
colnames(MR_snps)
length(which(MR_snps$P<=5E-8)) 
summary(MR_snps$P)
colnames(MR_snps) <- paste("Gut", colnames(MR_snps), sep = "_")
head(MR_snps)
Gut_SNPs <- MR_snps$SNP
Gut_SNPs <- as.vector(Gut_SNPs)

#Part 2 - terminal
fluidintel <- read.table("./fluidintelligencescore_20016.txt", sep="\t", header=T, colClasses = "character")
head(fluidintel)
colnames(fluidintel) <- paste("FI", colnames(fluidintel), sep = "_")
head(fluidintel)
dim(fluidintel)
merged_FI <- merge(MR_snps,fluidintel, by.x="Gut_SNP", by.y="FI_SNP")
dim(merged_FI) 
head(merged_FI)
save(merged_FI, file=paste0("Gut_FI.Rdata"))


#Part 3 - R
load("~/Documents/Gut microbiome and Cogitive Function/Fluid Intelligence/Gut_FI.RData")
colnames(merged_FI)
merged_FI <- merged_FI %>% rename( "FI_Effect_Allele" = "FI_ALLELE1", "FI_Other_Allele"="FI_ALLELE0", "FI_log_odds" = "FI_BETA",
                             "FI_allele_frequency" = "FI_A1FREQ", "FI_log_odds_se" = "FI_SE" ,
                             "Gut_Effect_Allele" = "Gut_Other Allele", "Gut_Other_Allele" = "Gut_Effect Allele")
merged_FI$FI_chr_pos <- paste0(merged_FI$FI_CHR, ":", merged_FI$FI_BP)
colnames(merged_FI)
dim(subset(merged_FI,Gut_Effect_Allele %in% "A" & Gut_Other_Allele %in% "T"))
dim(subset(merged_FI,Gut_Effect_Allele %in% "T" & Gut_Other_Allele %in% "A"))
dim(subset(merged_FI,Gut_Effect_Allele %in% "G" & Gut_Other_Allele %in% "C"))
dim(subset(merged_FI,Gut_Effect_Allele %in% "C" & Gut_Other_Allele %in% "G"))
table(duplicated(merged_FI))
merged_GF <- merged_FI %>% select("Gut_SNP","Gut_Taxon","Gut_Model","Gut_Effect_Allele","Gut_Other_Allele","Gut_CHR", "Gut_BP",
                               "Gut_EAF","Gut_Beta","Gut_SE" ,"Gut_P","Gut_N",
                               "FI_Effect_Allele", "FI_Other_Allele", "FI_CHR", "FI_BP", "FI_chr_pos",
                               "FI_allele_frequency", "FI_log_odds",  "FI_log_odds_se")
merged_GF[,c(6:12,15,16,18:20)] <- lapply(merged_GF[,c(6:12,15,16,18:20)],as.numeric)
effect_diff <- which(merged_GF$Gut_Effect_Allele != merged_GF$FI_Effect_Allele) 
merged_GF[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","FI_Effect_Allele","Gut_Other_Allele","FI_Other_Allele","Gut_EAF",
                        "FI_allele_frequency")]
cor(merged_GF$Gut_EAF,merged_GF$FI_allele_frequency) #-0.8946964
merged_GF$FI_allele_frequency[effect_diff] <- 1-merged_GF$FI_allele_frequency[effect_diff]
cor(merged_GF$Gut_EAF,merged_GF$FI_allele_frequency) #0.9905998
merged_GF$FI_flip_log_odds <- merged_GF$FI_log_odds
merged_GF$FI_flip_log_odds[effect_diff] <- merged_GF$FI_flip_log_odds[effect_diff]*(-1)
head(merged_GF)
dim(merged_GF)
merged_GF[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","FI_Other_Allele", "FI_log_odds", "FI_flip_log_odds")]
merged_GF[-effect_diff,c("Gut_SNP", "Gut_Effect_Allele","FI_Other_Allele", "FI_log_odds", "FI_flip_log_odds")]


#Part 4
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
meta_results <- metagen(wald_ratio,wald_ratio_se,comb.fixed=T,sm="OR") 
meta_results

mr_R2 <- as.data.frame(cbind(merged_GF$Gut_SNP, wald_ratio, wald_ratio_se, p)) %>% rename("SNP"=1)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)],as.numeric)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)], round, 5)
(mr_R2 <- mr_R2 %>% mutate(bonferonni = mr_R2$p*nrow(mr_R2), sig = ifelse(bonferonni < 0.05, print(TRUE), print(FALSE))) %>%
    arrange(wald_ratio) )

mr_results <- data.frame(matrix(c(as.character(merged_GF$Gut_SNP), as.numeric(round(wald_ratio,3)), round(wald_ratio_se,3), 
                                  round(p,5)), nrow=length(merged_GF$Gut_SNP), ncol=4))
names(mr_results) <- c("SNP","log_odds","se","p")
(twosampleResults_FI <- mr_results[order(mr_results$log_odds),])
setwd("~/Documents/Gut microbiome and Cogitive Function/Neale Biobank/")
write.csv(twosampleResults_FI,"R_twosample_results_Gut_FI.csv")

effect <- (as.numeric(c(wald_ratio[order(wald_ratio)],meta_results$TE.fixed,log(1.23)))[c(1:14)]) 
se <- c(wald_ratio_se[order(wald_ratio)],meta_results$seTE.fixed,(log(1.29)-log(1.17))/(1.96*2))[c(1:14)] 
snps_ow <- c(as.character(merged_GF$Gut_Taxon)[order(wald_ratio)]) 
(snps_FI <- data.frame(cbind(snps_ow,effect,se)))
setwd("~/Documents/Gut microbiome and Cogitive Function/Neale Biobank/")
png("./R_Gut_FI_names_forestplot.png")
metaplot(effect,se,labels=snps_ow,conf.level=0.95,logeffect=T,nn=0.1,boxsize=0.4, xlab="Odds ratio & 95% confidence interval",
         ylab="SNP",cex=0.7, colors=meta.colors(box=c(ifelse(mr_R2$bonferonni < 0.05, print("turquoise"), print("black")) ), 
                                                lines="gray", summary="black",
                                                zero="lightgray", mirror="lightblue", text="black",
                                                axes="black",background="white"), main = "UK Biobank Fluid Intelligence (FI) SNPs")
dev.off()



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#### Jansen Alzheimers clinical only #### 

library(metafor)
library(plyr) 
library(meta) 
library(rmeta) 

#Part 1 - terminal & R
setwd("~/Documents/Gut microbiome and Cogitive Function/")
MR_snps <- read_excel("MR genes.xls")
(MR_snps <- as.data.frame(MR_snps) %>% mutate(P = format(P, scientific = FALSE))  )
MR_snps[,c(7:16)] <- lapply(MR_snps[,c(7:16)],as.numeric)
dim(MR_snps)
colnames(MR_snps)
length(which(MR_snps$P<=5E-8)) 
summary(MR_snps$P)
MR_snps$chr_pos <- paste0(MR_snps$CHR, ":", MR_snps$BP)
Gut_SNPs <- MR_snps$chr_pos
Gut_SNPs <- as.vector(Gut_SNPs)
colnames(MR_snps) <- paste("Gut", colnames(MR_snps), sep = "_")
head(MR_snps)

#Part 2 - terminal
Alzheimers <- read.table("./alzheimers_metaanalysis_revised_samplesize_inc.txt", sep="\t", header=T, colClasses = "character")
Alzheimers <- as.data.frame(Alzheimers) %>% rename("A"=1)
Alzheimers <- as.data.frame(Alzheimers %>% separate_wider_delim(A, " ", names = c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", 
                                                      "P", "EAF","samplesize_outcome", "ncontrol_outcome", "ncase_outcome")))
Alzheimers$chr_pos <- paste0(Alzheimers$CHR, ":", Alzheimers$BP)
head(Alzheimers)
dim(Alzheimers)
colnames(Alzheimers) <- paste("CAlz", colnames(Alzheimers), sep = "_")
head(Alzheimers)
merged_CA <- merge(MR_snps,Alzheimers, by.x="Gut_chr_pos", by.y="CAlz_chr_pos")
dim(merged_CA) 
head(merged_CA)
save(merged_CA, file=paste0("Gut_CAlz.Rdata"))

#Part 3 - R
load("~/Documents/Gut microbiome and Cogitive Function/Revised Alzheimers/Gut_CAlz.Rdata")
colnames(merged_CA)
merged_CA <- merged_CA %>% rename( "CAlz_Effect_Allele" = "CAlz_A1", "CAlz_Other_Allele"="CAlz_A2", "CAlz_log_odds" = "CAlz_BETA",
                                   "CAlz_allele_frequency" = "CAlz_EAF", "CAlz_log_odds_se" = "CAlz_SE" ,
                                   "Gut_Effect_Allele" = "Gut_Other Allele", "Gut_Other_Allele" = "Gut_Effect Allele")
colnames(merged_CA)
dim(subset(merged_CA,Gut_Effect_Allele %in% "A" & Gut_Other_Allele %in% "T"))
dim(subset(merged_CA,Gut_Effect_Allele %in% "T" & Gut_Other_Allele %in% "A"))
dim(subset(merged_CA,Gut_Effect_Allele %in% "G" & Gut_Other_Allele %in% "C"))
dim(subset(merged_CA,Gut_Effect_Allele %in% "C" & Gut_Other_Allele %in% "G"))
table(duplicated(merged_CA))
merged_CAG <- merged_CA %>% select("Gut_SNP","Gut_Taxon","Gut_Model","Gut_Effect_Allele","Gut_Other_Allele","Gut_CHR",
                                   "Gut_BP", "Gut_EAF","Gut_Beta","Gut_SE" ,"Gut_P","Gut_N", 
                                  "CAlz_Effect_Allele", "CAlz_Other_Allele", "CAlz_CHR", "CAlz_BP", "Gut_chr_pos",
                                  "CAlz_allele_frequency", "CAlz_log_odds",  "CAlz_log_odds_se")
merged_CAG[,c(6:12,15,16,18:20)] <- lapply(merged_CAG[,c(6:12,15,16,18:20)],as.numeric)
effect_diff <- which(merged_CAG$Gut_Effect_Allele != merged_CAG$CAlz_Effect_Allele) 
merged_CAG[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","CAlz_Effect_Allele","Gut_Other_Allele","CAlz_Other_Allele","Gut_EAF",
                        "CAlz_allele_frequency")]
cor(merged_CAG$Gut_EAF,merged_CAG$CAlz_allele_frequency) #-0.998841
merged_CAG$CAlz_allele_frequency[effect_diff] <- 1-merged_CAG$CAlz_allele_frequency[effect_diff]
cor(merged_CAG$Gut_EAF,merged_CAG$CAlz_allele_frequency) #0.9390883
merged_CAG$CAlz_flip_log_odds <- merged_CAG$CAlz_log_odds
merged_CAG$CAlz_flip_log_odds[effect_diff] <- merged_CAG$CAlz_flip_log_odds[effect_diff]*(-1)
head(merged_CAG)
dim(merged_CAG)
merged_CAG[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","CAlz_Other_Allele", "CAlz_log_odds", "CAlz_flip_log_odds")]
merged_CAG[-effect_diff,c("Gut_SNP", "Gut_Effect_Allele","CAlz_Other_Allele", "CAlz_log_odds", "CAlz_flip_log_odds")]

#Part 4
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
(meta_results <- metagen(wald_ratio,wald_ratio_se,comb.fixed=T,sm="OR") )

mr_R2 <- as.data.frame(cbind(merged_CAG$Gut_SNP, wald_ratio, wald_ratio_se, p)) %>% rename("SNP"=1)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)],as.numeric)
mr_R2[,c(2:4)] <- lapply(mr_R2[,c(2:4)], round, 5)
(mr_R2 <- mr_R2 %>% mutate(bonferonni = mr_R2$p*nrow(mr_R2), sig = ifelse(bonferonni < 0.05, print(TRUE), print(FALSE))) %>%
    arrange(wald_ratio) )

mr_results <- data.frame(matrix(c(as.character(merged_CAG$Gut_SNP), as.numeric(round(wald_ratio,3)), round(wald_ratio_se,3), 
                                  round(p,5)), nrow=length(merged_CAG$Gut_SNP), ncol=4))
names(mr_results) <- c("SNP","log_odds","se","p")
(twosampleResults_CAlz <- mr_results[order(mr_results$log_odds),])
setwd("~/Documents/Gut microbiome and Cogitive Function/Revised Alzheimers/")
write.csv(twosampleResults_CAlz,"R_twosample_results_Gut_CAlz.csv")

effect <- (as.numeric(c(wald_ratio[order(wald_ratio)],meta_results$TE.fixed,log(1.23)))[c(1:13)]) 
se <- c(wald_ratio_se[order(wald_ratio)],meta_results$seTE.fixed,(log(1.29)-log(1.17))/(1.96*2))[c(1:13)] 
snps_ow <- c(as.character(merged_CAG$Gut_Taxon)[order(wald_ratio)]) 
(snps_CAlz <- data.frame(cbind(snps_ow,effect,se)))
setwd("~/Documents/Gut microbiome and Cogitive Function/Revised Alzheimers/")
png("./R_Gut_CAlz_names_forestplot.png")
metaplot(effect,se,labels=snps_ow,conf.level=0.95,logeffect=T,nn=0.1,boxsize=0.4, xlab="Odds ratio & 95% confidence interval",
         ylab="SNP",cex=0.7, colors=meta.colors(box=c(ifelse(mr_R2$bonferonni < 0.05, print("turquoise"), print("black")) ), 
                                                lines="gray", summary="black",
                                                zero="lightgray", mirror="lightblue", text="black",
                                                axes="black",background="white"), main = "Jansen Alzheimers Step 1 (CAlz) SNPs")
dev.off()


#### Reaction Time ####
#Part 1
setwd("~/Documents/Gut microbiome and Cogitive Function/")
MR_snps <- read_excel("MR genes.xls")
(MR_snps <- as.data.frame(MR_snps) %>% mutate(P = format(P, scientific = FALSE))  )
MR_snps[,c(7:16)] <- lapply(MR_snps[,c(7:16)],as.numeric)
dim(MR_snps)
colnames(MR_snps)
length(which(MR_snps$P<=5E-8)) 
summary(MR_snps$P)
Gut_SNPs <- MR_snps$SNP
Gut_SNPs <- as.vector(Gut_SNPs)
colnames(MR_snps) <- paste("Gut", colnames(MR_snps), sep = "_")
head(MR_snps)

#Part 2
RT <- read.table("./ukb-b-16287.txt", sep="\t", header=T, colClasses = "character")
colnames(RT) <- c("X1", "X2", "SNP", "A1", "A2", "X3","PASS", "AF", "ES", "X4")
(matches <- unique(grep(paste(Gut_SNPs, collapse="|"), RT$SNP, value=TRUE)) )
colnames(RT) <- paste("RT", colnames(RT), sep = "_")
head(RT)
merged_RT <- merge(MR_snps,RT, by.x="Gut_SNP", by.y="RT_SNP")
dim(merged_RT) 
head(merged_RT)
save(merged_RT, file=paste0("Gut_RT.Rdata"))

#Part 3
setwd("~/Documents/Gut microbiome and Cogitive Function/Reaction Time/")
load("~/Documents/Gut microbiome and Cogitive Function/Reaction Time/Gut_RT.Rdata")
colnames(merged_RT)
merged_RT <- merge(merged_RT[-c(4,5)], MR_snps[c(3:5)], by = "Gut_SNP")[c(1:3,25,26,4:24)]
merged_RT <- merged_RT %>% rename("Gut_Effect_Allele" = "Gut_Other Allele", "Gut_Other_Allele" = "Gut_Effect Allele",
                                  "RT_CHR" ="RT_X1", "RT_BP" = "RT_X2", "RT_Other_Allele" = "RT_A2", 
                                  "RT_Effect_Allele" = "RT_A1")
#Reference/Effect allele = A1, Alternative/Other allele = A2
colnames(merged_RT)
dim(subset(merged_RT,Gut_Effect_Allele %in% "A" & Gut_Other_Allele %in% "T"))
dim(subset(merged_RT,Gut_Effect_Allele %in% "T" & Gut_Other_Allele %in% "A"))
dim(subset(merged_RT,Gut_Effect_Allele %in% "G" & Gut_Other_Allele %in% "C"))
dim(subset(merged_RT,Gut_Effect_Allele %in% "C" & Gut_Other_Allele %in% "G"))
table(duplicated(merged_RT))
(merged_RTG <- merged_RT %>% select("Gut_Taxon","Gut_Model", "Gut_CHR", "Gut_BP", "Gut_SNP","Gut_Effect_Allele",
                                    "Gut_Other_Allele","Gut_EAF", "Gut_Beta","Gut_SE" ,"Gut_P", 
                                    "RT_CHR", "RT_BP", "RT_Effect_Allele", "RT_Other_Allele", "RT_AF", "RT_X4") %>% 
    separate(RT_X4, c("RT_X1", "RT_X2", "RT_X3", "RT_X4", "RT_X5"), sep = ":") %>% 
    separate(RT_AF, c("AF", "RT_allele_frequency"), sep = "=") %>% 
    select(-c("AF", "RT_X5", "RT_X4")) %>% 
    rename("RT_log_odds" = "RT_X1", "RT_log_odds_se" = "RT_X2", "RT_log10(P)"="RT_X3")  )
merged_RTG[,c(8:11,16:18)] <- lapply(merged_RTG[,c(8:11,16:18)],as.numeric)
effect_diff <- which(merged_RTG$Gut_Effect_Allele != merged_RTG$RT_Effect_Allele) 
merged_RTG[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","RT_Effect_Allele","Gut_Other_Allele","RT_Other_Allele","Gut_EAF",
                         "RT_allele_frequency")]
cor(merged_RTG$Gut_EAF,merged_RTG$RT_allele_frequency) #0.8955834
merged_RTG$RT_allele_frequency[effect_diff] <- 1-merged_RTG$RT_allele_frequency[effect_diff]
cor(merged_RTG$Gut_EAF,merged_RTG$RT_allele_frequency) #0.9906337. -0.8955834
merged_RTG$RT_flip_log_odds <- merged_RTG$RT_log_odds
merged_RTG$RT_flip_log_odds[effect_diff] <- merged_RTG$RT_flip_log_odds[effect_diff]*(-1)
head(merged_RTG)
dim(merged_RTG)
merged_RTG[effect_diff,c("Gut_SNP", "Gut_Effect_Allele","RT_Other_Allele", "RT_log_odds", "RT_flip_log_odds")]
merged_RTG[-effect_diff,c("Gut_SNP", "Gut_Effect_Allele","RT_Other_Allele", "RT_log_odds", "RT_flip_log_odds")]

#Part 4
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
library(metafor)
library(meta) 
library(rmeta) 
(meta_results <- metagen(wald_ratio,wald_ratio_se,comb.fixed=T,sm="OR") )
mr_R4 <- as.data.frame(cbind(merged_RTG$Gut_SNP, wald_ratio, wald_ratio_se, p)) %>% rename("SNP"=1)
mr_R4[,c(2:4)] <- lapply(mr_R4[,c(2:4)],as.numeric)
mr_R4[,c(2:4)] <- lapply(mr_R4[,c(2:4)], round, 5)
(mr_R4 <- merge(mr_R4 %>% mutate(bonferonni = mr_R4$p*nrow(mr_R4), sig = ifelse(bonferonni < 0.05, print(TRUE), print(FALSE))) %>%
                  arrange(wald_ratio), MR_snps[c(1,3)],  by.x = "SNP", by.y = "Gut_SNP") )

mr_results <- data.frame(matrix(c(as.character(merged_RTG$Gut_SNP), as.numeric(round(wald_ratio,3)), round(wald_ratio_se,3), 
                                  round(p,5)), nrow=length(merged_RTG$Gut_SNP), ncol=4))
names(mr_results) <- c("SNP","log_odds","se","p")
(twosampleResults_RT <- mr_results[order(mr_results$log_odds),])
setwd("~/Documents/Gut microbiome and Cogitive Function/Reaction Time/")
write.csv(twosampleResults_RT,"R_twosample_results_Gut_RT.csv")

effect <- (as.numeric(c(wald_ratio[order(wald_ratio)],meta_results$TE.fixed,log(1.23)))[c(1:14)]) 
se <- c(wald_ratio_se[order(wald_ratio)],meta_results$seTE.fixed,(log(1.29)-log(1.17))/(1.96*2))[c(1:14)] 
snps_ow <- c(as.character(merged_RTG$Gut_Taxon)[order(wald_ratio)]) 
(snps_RT <- data.frame(cbind(snps_ow,effect,se)))
setwd("~/Documents/Gut microbiome and Cogitive Function/Reaction Time/")
png("./R_Gut_RT_names_forestplot.png")
metaplot(effect,se,labels=snps_ow,conf.level=0.95,logeffect=T,nn=0.1,boxsize=0.4, xlab="Odds ratio & 95% confidence interval",
         ylab="SNP",cex=0.7, colors=meta.colors(box=c(ifelse(mr_R4$bonferonni < 0.05, print("turquoise"), print("black")) ), 
                                                lines="gray", summary="black",
                                                zero="lightgray", mirror="lightblue", text="black",
                                                axes="black",background="white"), main = "Reaction Time SNPs")
dev.off()


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~



#### Summary ####
setwd("~/Documents/Gut microbiome and Cogitive Function/")
results_Gut_RT <- read.csv("Reaction Time/R_twosample_results_Gut_RT.csv")

#

#### Steiger Testing ####

#(in terminal)

#Step 1 - exposure data
MR_snps <- read_excel("MR genes.xls")
(MR_snps <- as.data.frame(MR_snps) %>% mutate(P = format(P, scientific = FALSE))   %>% 
    rename("effect_allele" = "Other Allele", "other_allele" = "Effect Allele") )
MR_snps[,c(7:16)] <- lapply(MR_snps[,c(7:16)],as.numeric)
exposure_snps <- MR_snps %>% select(SNP, Beta, SE, effect_allele, other_allele, EAF, P, N ) %>% 
  rename("beta" = 2,  "se"=3, eaf =6, pval = 7, samplesize = 8) 
(exposure_dat <- format_data(exposure_snps, type = "exposure") )

#Step 2 - Alzheimer meta analysis (Alz)
#Step 2a - outcome data
Alzheimers <- read.table("./AD_sumstats_Jansenetal_2019sept.txt", sep="\t", header=T, colClasses = "character")
outcome_snps <- as.data.frame(Alzheimers) %>% select(SNP, BETA, SE, A1, A2, EAF, P,Nsum) %>% 
  rename(beta = 2,  se=3, effect_allele = 4, other_allele=5, eaf =6, pval = 7, samplesize = 8) 
outcome_dat <- format_data(outcome_snps, type = "outcome")
#Step 2b - harmonise
dat <- harmonise_data(exposure_dat, outcome_dat)
dat[,c(6:9,14,15,19,20)] <- lapply(dat[,c(6:9,14,15,19,20)],as.numeric)
head(dat)
#Step 2c - steiger
(steiger_Alz <- steiger_filtering(dat))
write.csv(steiger_Alz,"steiger_Alz.csv")

#Step 3 - Fluid Intelligence (FI)
rm(dat, outcome_snps, outcome_dat, steiger_FI)
#Step 3a - outcome data
fluidintel <- read.table("./fluidintelligencescore_20016.txt", sep="\t", header=T, colClasses = "character")
head(fluidintel)
outcome_snps <- as.data.frame(fluidintel) %>% select(SNP, BETA, SE, ALLELE1, ALLELE0, A1FREQ, P_LINREG) %>% 
  rename(beta = 2,  se=3, effect_allele = 4, other_allele=5, eaf =6, pval = 7) %>%
  mutate(samplesize = "149051")
outcome_dat <- format_data(outcome_snps, type = "outcome")
#Step 3b - harmonise
dat <- harmonise_data(exposure_dat, outcome_dat)
dat[,c(6:9,14,15,19,20)] <- lapply(dat[,c(6:9,14,15,19,20)],as.numeric)
head(dat)
#Step 3c - steiger
(steiger_FI <- steiger_filtering(dat))
write.csv(steiger_FI,"steiger_FI.csv")

#Step 4 - Clinical Alzheimers only (CAlz)
rm(dat, outcome_snps, outcome_dat, steiger_CAlz)
#Step 4a - outcome data
#Part 2 - terminal
CAlzheimers <- read.table("./alzheimers_metaanalysis_revised_samplesize_inc.txt", sep="\t", header=T, colClasses = "character")
CAlzheimers <- as.data.frame(CAlzheimers) %>% rename("A"=1)
CAlzheimers <- as.data.frame(CAlzheimers %>% separate_wider_delim(A, " ", names = c("SNP", "CHR", "BP", "effect_allele", 
                                                                                    "other_allele", "beta", "se", "pval", "eaf","samplesize", "ncontrol_outcome",
                                                                                    "ncase_outcome")))
head(CAlzheimers)
outcome_snps <- as.data.frame(CAlzheimers) %>% select(SNP, beta, se, effect_allele, other_allele, eaf, pval, samplesize)
outcome_dat <- format_data(outcome_snps, type = "outcome")
#Step 4b - harmonise
dat <- harmonise_data(exposure_dat, outcome_dat)
dat[,c(6:9,14,15,19,20)] <- lapply(dat[,c(6:9,14,15,19,20)],as.numeric)
head(dat)
#Step 4c - steiger
(steiger_CAlz <- steiger_filtering(dat))
write.csv(steiger_CAlz,"steiger_CAlz.csv")

#Step 5 - Reaction Time (RT)
rm(dat, outcome_snps, outcome_dat, steiger_RT)
#Step 5a - outcome data
RT <- read.table("./ukb-b-16287.txt", sep="\t", header=T, colClasses = "character")
colnames(RT) <- c("chr", "bp", "SNP", "other_allele", "effect_allele", "X3","PASS", "AF", "ES", "X4")
RT <- RT %>% separate(X4, c("beta", "se", "pval", "eaf", "RT_X5"), sep = ":") %>% mutate(samplesize = "459523")
outcome_snps <- as.data.frame(RT) %>% select(SNP, beta, se, effect_allele, other_allele, eaf, pval, samplesize)
outcome_dat <- format_data(outcome_snps, type = "outcome")
#Step 5b - harmonise
dat <- harmonise_data(exposure_dat, outcome_dat)
dat[,c(6:9,14,15,19,20)] <- lapply(dat[,c(6:9,14,15,19,20)],as.numeric)
head(dat)
#Step 5c - steiger
(steiger_RT <- steiger_filtering(dat))
write.csv(steiger_RT,"steiger_RT.csv")

#Step 6
#(in local R)
setwd("~/Documents/Gut microbiome and Cogitive Function/")
#Step 6a - Alz
steiger_Alz <- as.data.frame(read_csv("Summary results/steiger_Alz.csv"))[-c(1)]
(steiger_Alz_2 <- merge(steiger_Alz[c(1,32,34,36,37)], MR_snps[c(1:3)], by = "SNP"))
(steiger_Alz_2 <- merge(steiger_Alz_2, Table_1_GutSNPs_with_Fstats[c(1,16,17)]))[c(1,6,7)]
#Step 6b - CAlz
steiger_CAlz <- as.data.frame(read_csv("Summary results/steiger_CAlz.csv"))[-c(1)]
(steiger_CAlz_2 <- merge(steiger_CAlz[c(1,32,34,36,37)], MR_snps[c(1:3)], by = "SNP"))
#Step 6c - FI
steiger_FI <- as.data.frame(read_csv("Summary results/steiger_FI.csv"))[-c(1)]
(steiger_FI_2 <- merge(steiger_FI[c(1,32,34,36,37)], MR_snps[c(1:3)], by = "SNP"))
#Step 6d - RT
steiger_RT <- as.data.frame(read_csv("Summary results/steiger_RT.csv"))[-c(1)]
(steiger_RT_2 <- merge(steiger_RT[c(1,32,34 ,36,37)], MR_snps[c(1:3)], by = "SNP"))
#Step 6e - summary (Sup Table 3)
(steiger <- data.frame(rbind(steiger_Alz_2 %>% mutate("Data" = "Jansen Alzheimers meta-analysis"),
                             steiger_CAlz_2 %>% mutate("Data" = "Alzheimers clinical cases"),
                             steiger_FI_2 %>% mutate("Data" = "UK Biobank Fluid Intelligence"),
                             steiger_RT_2 %>% mutate("Data" = "UK Biobank Reaction Time"))[c(8,6,7,1,2:5)]) )
steiger %>% filter(steiger_pval < (0.05/14))
steiger %>% filter(Data == "Jansen Alzheimers meta-analysis") %>% filter(Taxon == "G_Dialister")
steiger %>% filter(Data == "Alzheimers clinical cases") %>% filter(Taxon == "G_Dialister")
steiger %>% filter(Data == "UK Biobank Fluid Intelligence") %>% filter(Taxon == "G_u_P_Firmicutes") %>% filter(Model == "AB")
