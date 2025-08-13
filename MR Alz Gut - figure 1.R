#rm(list=ls())

#################################################################################################################
################################### FOREST PLOT FOR GUT MICROBIOME MR ###########################################
#################################################################################################################
devtools::install_github("NightingaleHealth/ggforestplot")
install.packages("ggforestplot")
library(ggplot2)
library(dplyr)
library(knitr)
library(data.table)
library(patchwork)
library(tidyr)
library(ggforestplot)
library(purrr)
library(wesanderson)

# set colours for plot 
colours <- names(wes_palettes)
discrete_palette <- wes_palette(colours[8], type = "discrete")

#set working directory and read in data 
#reading in results from a main MR analysis (instruments selected at p <5x10-8) and a sensitivity analysis (instruments selected at p<1x10-5)


setwd("~/Documents/Gut microbiome and Cogitive Function/")
load("~/Documents/Gut microbiome and Cogitive Function/MR_Gut_Alz_CAlz.Rdata")

main <- data.frame(merge(twosampleResults_Alz, MR_snps[c(1,3)], by.x = "Alz_SNP", by.y = "Gut_SNP") %>% arrange(Alz_log_odds) %>% select("Gut_Taxon"), 
                   c("Jansen Alzheimers All"), twosampleResults_Alz %>% arrange(Alz_log_odds) %>% select("Alz_SNP"), 
                   merge(twosampleResults_Alz, MR_snps[c(2,3)], by.x = "Alz_SNP", by.y = "Gut_SNP") %>% arrange(Alz_log_odds) %>% select("Gut_Model"),
                   twosampleResults_Alz[c(2,3,6)] %>% arrange(Alz_log_odds))
colnames(main) <- c("exposure", "outcome", "snp", "method","beta", "se", "p")
main <- (main %>% mutate(exposure = str_replace(main$exposure, "_u_", "_unclassified_") ) %>%
                  mutate(exp = paste0(exposure, "_", method) ) )[c(8,2:7)] %>% rename("exposure" = 1)
main <- subset(main,exposure=="G_Dialister_P/A"| exposure=="G_Ruminococcus_P/A"|
                 exposure=="G_unclassified_F_Porphyromonadaceae_AB"|
                 exposure=="G_unclassified_P_Firmicutes_AB" | exposure=="G_Parabacteroides_AB")
main$lower <- main$beta - 1.96*main$se
main$upper <- main$beta + 1.96*main$se

#G_u_P_Firmicutes, G_Parabacteroides, G_Ruminococcus, G_u_F_Porphyromonadaceae, G_Dialister

main_RT <- data.frame(merge(twosampleResults_RT, MR_snps[c(1,3)], by.x = "RT_SNP", by.y = "Gut_SNP") %>% arrange(RT_log_odds) %>% select("Gut_Taxon"), 
                   c("Reaction Time"), twosampleResults_RT %>% arrange(RT_log_odds) %>% select("RT_SNP"), 
                   merge(twosampleResults_RT, MR_snps[c(2,3)], by.x = "RT_SNP", by.y = "Gut_SNP") %>% arrange(RT_log_odds) %>% select("Gut_Model"),
                   twosampleResults_RT[c(2,3,6)] %>% arrange(RT_log_odds))
colnames(main_RT) <- c("exposure", "outcome", "snp", "method","beta", "se", "p")
main_RT <- (main_RT %>% mutate(exposure = str_replace(main_RT$exposure, "_u_", "_unclassified_") ) %>%
           mutate(exp = paste0(exposure, "_", method) ) )[c(8,2:7)] %>% rename("exposure" = 1)
main_RT <- subset(main_RT,exposure=="G_Dialister_P/A"| exposure=="G_Ruminococcus_P/A"|
                 exposure=="G_unclassified_F_Porphyromonadaceae_AB"|
                 exposure=="G_unclassified_P_Firmicutes_AB" | exposure=="G_Parabacteroides_AB")
main_RT$lower <- main_RT$beta - 1.96*main_RT$se
main_RT$upper <- main_RT$beta + 1.96*main_RT$se

main_CA <- data.frame(merge(twosampleResults_CAlz, MR_snps[c(1,3)], by.x = "CAlz_SNP", by.y = "Gut_SNP") %>% arrange(CAlz_log_odds) %>% select("Gut_Taxon"), 
                   c("Jansen Alzheimers Clinical"), twosampleResults_CAlz %>% arrange(CAlz_log_odds) %>% select("CAlz_SNP"), 
                   merge(twosampleResults_CAlz, MR_snps[c(2,3)], by.x = "CAlz_SNP", by.y = "Gut_SNP") %>% arrange(CAlz_log_odds) %>% select("Gut_Model"),
                   twosampleResults_CAlz[c(2,3,6)] %>% arrange(CAlz_log_odds))
colnames(main_CA) <- c("exposure", "outcome", "snp", "method","beta", "se", "p")
main_CA <- (main_CA %>% mutate(exposure = str_replace(main_CA$exposure, "_u_", "_unclassified_") ) %>%
           mutate(exp = paste0(exposure, "_", method) ) )[c(8,2:7)] %>% rename("exposure" = 1)
main_CA <- subset(main_CA,exposure=="G_Dialister_P/A"| exposure=="G_Ruminococcus_P/A"|
                 exposure=="G_unclassified_F_Porphyromonadaceae_AB"|
                 exposure=="G_unclassified_P_Firmicutes_AB" | exposure=="G_Parabacteroides_AB")
main_CA$lower <- main_CA$beta - 1.96*main_CA$se
main_CA$upper <- main_CA$beta + 1.96*main_CA$se

main_FI <- data.frame(merge(twosampleResults_FI, MR_snps[c(1,3)], by.x = "FI_SNP", by.y = "Gut_SNP") %>% arrange(FI_log_odds) %>% select("Gut_Taxon"), 
                      c("Fluid Intelligence"), twosampleResults_FI %>% arrange(FI_log_odds) %>% select("FI_SNP"), 
                      merge(twosampleResults_FI, MR_snps[c(2,3)], by.x = "FI_SNP", by.y = "Gut_SNP") %>% arrange(FI_log_odds) %>% select("Gut_Model"),
                      twosampleResults_FI[c(2,3,6)] %>% arrange(FI_log_odds)) %>% mutate(FI_log_odds = FI_log_odds*(-1) )
colnames(main_FI) <- c("exposure", "outcome", "snp", "method","beta", "se", "p")
main_FI <- (main_FI %>% mutate(exposure = str_replace(main_FI$exposure, "_u_", "_unclassified_") ) %>%
              mutate(exp = paste0(exposure, "_", method) ) )[c(8,2:7)] %>% rename("exposure" = 1)
main_FI <- subset(main_FI,exposure=="G_Dialister_P/A"| exposure=="G_Ruminococcus_P/A"|
                    exposure=="G_unclassified_F_Porphyromonadaceae_AB"|
                    exposure=="G_unclassified_P_Firmicutes_AB" | exposure=="G_Parabacteroides_AB")
main_FI$lower <- main_FI$beta - 1.96*main_FI$se
main_FI$upper <- main_FI$beta + 1.96*main_FI$se

#join datasets together 
plot_data <- rbind(main_RT, main, main_CA, main_FI)[-c(4)]

(selected_gut <- merge(unique(rbind(all_gut %>% mutate(direction = ifelse(CAlz_direction == Alz_direction, print(TRUE), print(FALSE)) ) %>% 
                                      filter(direction == TRUE) %>% 
                                      mutate(direction_UK = ifelse(CAlz_direction != FI_direction, print(TRUE), print(FALSE))) %>% 
                                      filter(direction_UK == TRUE) ,
                                    all_gut %>% mutate(direction = ifelse(CAlz_direction == Alz_direction, print(TRUE), print(FALSE)) ) %>% 
                                      filter(direction == TRUE) %>%
                                      mutate(direction_UK = ifelse(CAlz_direction == RT_direction, print(TRUE), print(FALSE))) %>% 
                                      filter(direction_UK == TRUE) ) ) %>% 
                              select(Gut_Taxon, SNP, FI_log_odds, FI_se, FI_bonferonni, 
                                                   CAlz_log_odds, CAlz_se, CAlz_bonferonni, Alz_log_odds, Alz_se, 
                                                   Alz_bonferonni, RT_log_odds, RT_se, RT_bonferonni, FI_direction, 
                                                   CAlz_direction, Alz_direction, RT_direction),
                        MR_snps[c(2,3)], by.x = "SNP", by.y = "Gut_SNP")[c(1,2,19,3:18)])
setwd("~/Documents/Gut microbiome and Cogitive Function/Summary results/")
write.csv(selected_gut, "Consistent_Gut_SNPs.csv", row.names = FALSE)

##################################################################################################################
#####################################      PLOTTING    #######################################################
##################################################################################################################

plot_data <- rbind(main_RT, main, main_CA, main_FI)[-c(4)]
plot_data$exposure <- str_replace_all(plot_data$exposure,"unclassified","u")
plot_data$exposure <- str_replace_all(plot_data$exposure,"_AB"," (AB)")
plot_data$exposure <- str_replace_all(plot_data$exposure,"_P/A"," (P/A)")
plot_data$exposure <- str_replace_all(plot_data$exposure,"_",". ")
plot_data$outcome <- str_replace_all(plot_data$outcome,"Jansen Alzheimers All","Proxy and Clinical AD")
plot_data$outcome <- str_replace_all(plot_data$outcome,"Jansen Alzheimers Clinical","Clinical AD")
(data_1 <- as_tibble(plot_data[c(1,2,3:8)] %>% arrange(exposure) %>% mutate(pvalue = ifelse(p<1, p, 1)) %>% select(-c("p")) %>%
                      rename("name" = 1, "data" = 2)) )
setwd("~/Documents/Gut microbiome and Cogitive Function/")
write.csv(data_1, "Consistent_Gut_SNPs_full.csv", row.names = FALSE)

png("./Summary results/R_Gut_Select_names_forestplot.png", width = 1000, height = 800)
forestplot( df = data_1, estimate = beta, xlim = c(-2.25,1),  colour = data, palette=discrete_palette,
  xlab = "Alzheimer odds", xlog = FALSE)
dev.off()
pdf("./Paper Sept Version/Figure 1.pdf", width = 8, height = 4.5)
forestplot( df = data_1, estimate = beta, xlim = c(-2.25,1),  colour = data, palette=discrete_palette,
            xlab = "Alzheimer odds", xlog = FALSE, axes = (cex = 0.6))
dev.off()

forestplot( df = data_1, estimate = beta,   colour = data, palette=discrete_palette,
            xlab = "Alzheimer odds ratio", logodds = TRUE, xlim = c(0.1,2)) 
