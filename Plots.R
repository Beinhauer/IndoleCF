library(data.table)
library(ggplot2)
library(ggtext)
library(ggsignif)
library(dplyr)
library(plyr)
library(tidyr)
library(ggh4x)

dis_cols <- c("Con" = "#1b9e77", "CD" = "#d95f02", "UC" = "#7570b3")

#------------- Alpha Diversity ----------------#
################################################

alpha_div <- fread("output/tables/alpha_diversity.tsv")
alpha_div$disease <- factor(alpha_div$disease, levels=c("Control", "CD", "UC"))

alpha_div <- alpha_div %>%
  mutate(disease = recode(disease, "Control" = "Con"))

ad_pval <- fread("output/tables/alpha_diversity_pval.tsv")

ad_pval <- ad_pval %>%
  mutate(group1 = recode(group1, "Control" = "Con")) %>%
  mutate(group2 = recode(group2, "Control" = "Con"))

ad_signif_list <- lapply(1:nrow(ad_pval), function(i) c(ad_pval$group1[i], ad_pval$group2[i]))
ad_annotations_list <- ad_pval$annotations

a_sh <-ggplot(alpha_div, aes(disease, shannon))+
  geom_boxplot(outlier.shape = 1, linewidth = 0.4)+
  scale_y_continuous(limits = c(0.2,6))+
  guides(fill="none")+
  labs(x = NULL, y = "**Shannon index**")+
  geom_signif(comparisons = ad_signif_list,
              annotations = ad_annotations_list,
              y_position = 5.1,
              step_increase = 0.08,
              tip_length = 0.02, size = 0.3, textsize = 4.5, vjust = 0.5)+
  theme_classic()+
  theme(panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 8),
        axis.title.y = element_markdown(size = 8))

ggsave("output/plots/alpha_diversity_boxplot.png", a_sh, width = 7, height = 6.5, unit = "cm")

#################################################
#----------- Beta diversity -------------------#
#################################################

pcoa_dt <- fread("output/tables/pcoa.tsv")
pcoa_dt$disease <- as.factor(pcoa_dt$disease)
pcoa_dt$disease <- factor(pcoa_dt$disease, levels = c("Control", "CD", "UC"))

pcoa_dt <- pcoa_dt %>%
  mutate(disease = recode(disease, "Control" = "Con"))
adonis_result <- fread("output/stat_adjusted/beta_div_permanova.tsv")

R2 <- round(as.numeric(adonis_result$R2[5]),4)
pvalue <- signif(adonis_result$`Pr(>F)`[5],4)

p_bc <- ggplot(pcoa_dt, aes(PC1, PC2, color=disease))+
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3)+
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.3)+
  geom_point(shape = 1, size = 1)+
  scale_colour_manual(values= dis_cols)+
  stat_ellipse(level=0.95, linetype = 1, alpha = 1, linewidth = 0.4)+
  labs(x = "**Coordinate 1**",
       y = "**Coordinate 2**",
       color = NULL,
       subtitle = paste0("R<sup>2</sup>: ", R2, sprintf(", p = %.4f", pvalue)))+
  theme_classic()+
  theme(panel.grid.major = element_line(color = "grey95", linewidth = 0.3),
        panel.grid.minor = element_line(color = "grey95", linewidth = 0.3),
        panel.border = element_rect(linewidth = 0.4, color="black"),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 8),
        plot.subtitle = element_markdown(size = 8),
        axis.title.x = element_markdown(size = 8),
        axis.title.y = element_markdown(size = 8),
        legend.text = element_text(size = 8))

ggsave("output/plots/bc_dist_PCoA2_vegdist.png", p_bc, width = 9, height = 6.5, unit = "cm")

######################################################
#------------ Phyla abundance -----------------------#
######################################################

phyla_mean <- fread("output/tables/phyla_mean_sd.tsv")
phyla_mean[, Phylum := gsub("p__", "", Phylum)]
phyla_mean <- phyla_mean %>%
  mutate(Phylum = recode(Phylum, "Campylobacterota" = "Others",
                         "Cyanobacteria" = "Others",
                         "Desulfobacterota" = "Others",
                         "Fusobacteriota" = "Others",
                         "Methanobacteriota" = "Others",
                         "Firmicutes_B" = "Others", 
                         "Firmicutes_A" = "Firmicutes A",
                         "Firmicutes_C" = "Firmicutes C",
                         "Firmicutes" = "Firmicutes",
                         "Verrucomicrobiota"="Verrucomicrobiota",
                         "Proteobacteria"="Proteobacteria",
                         "Actinobacteriota"="Actinobacteriota",
                         "Bacteroidota"="Bacteroidota"))
phyla_mean$Phylum <- as.factor(phyla_mean$Phylum)
phyla_mean$Phylum <- factor(phyla_mean$Phylum, levels = c("Others", "Verrucomicrobiota", "Proteobacteria", "Actinobacteriota",
                                                          "Bacteroidota","Firmicutes", "Firmicutes C", "Firmicutes A"))
phyla_mean$disease <- as.factor(phyla_mean$disease)
phyla_mean$disease <- factor(phyla_mean$disease, levels = c("Control", "CD", "UC"))

phyla_mean <- phyla_mean %>%
  mutate(disease = recode(disease, "Control" = "Con"))

phylcol <- c("Firmicutes A" = "#1b9e77", "Firmicutes C" = "#d95f02", "Firmicutes" = "#7570b3", "Bacteroidota" = "#e7298a",
             "Actinobacteriota"= "#66a61e", "Proteobacteria" = "#e6ab02", "Verrucomicrobiota" = "#a6761d", "Others" = "#666666")

p_phyla <- ggplot(phyla_mean, aes(x=disease, y=mean, fill=Phylum))+
  geom_bar(stat="identity", position = "stack")+
  scale_y_continuous(labels = function(x) x*100, limits = c(0,1.1), expand = c(0,0))+
  scale_fill_manual(values = phylcol)+
  labs(x=NULL, y = "**Mean relative abundance** [%]", fill="**Phylum**")+
  coord_cartesian(ylim = c(0,1))+
  theme_classic()+
  theme(panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text.y = element_text(size = 8, color = "black"),
        axis.text.x = element_text(size = 8, color = "black"),
        axis.title.y = element_markdown(size = 8),
        legend.title = element_markdown(size = 8),
        legend.key.height = unit(4, "mm"),
        legend.key.width = unit(4, "mm"),
        legend.text = element_markdown(size = 8))

ggsave("output/plots/mean_relative_abundance_phyla.png", p_phyla, width = 9, height = 6.5, units = "cm")

##################################################################
#---------------- FB Ratio --------------------------------------#
##################################################################

fb <- fread("output/tables/FB_ratio.tsv")
fb$disease <- as.factor(fb$disease)
fb$disease <- factor(fb$disease, levels = c("Control", "CD", "UC"))

fb <- fb %>%
  mutate(disease = recode(disease, "Control" = "Con"))

fb_pl <- ggplot(fb, aes(disease, FB_ratio))+
  geom_boxplot(outlier.shape = 21, linewidth = 0.4)+
  coord_transform(y = "log10", ylim = c(1e-2, 1e6))+
  scale_y_continuous(breaks = c(10^-2, 10^0, 10^2, 10^4, 10^6), labels = scales::label_math(10^.x, format = log10))+
  geom_signif(y_position = c(4.8e5),
             xmin = c("Con"),
             xmax = c("UC"),
             annotations = c("ns"), textsize = 2.7,
             tip_length = 5 , size = 0.3)+
  geom_signif(y_position = c( 1e5),
              xmin = c( "Con"),
              xmax = c( "CD"),
              annotations = c("ns"), textsize = 2.7,
              tip_length = 1 , size = 0.3)+
  geom_signif(y_position = c(1.7e5),
              xmin = c( "CD"),
              xmax = c("UC"),
              annotations = c( "ns"), textsize = 2.7,
              tip_length = 2 , size = 0.3)+
  labs(x = NULL, y = "**F/B ratio**")+
  theme_classic()+
  theme(legend.position = "null",
        panel.grid.major.x = element_line(color = "grey95", linewidth = 0.3),
        panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 8),
        axis.title.y = element_markdown(size = 8))

ggsave("output/plots/fb_ratio.png", fb_pl, width = 7, height = 6.5, units = "cm")

################################################################################
#------------ Indole salvager and producer total relative abundance -----------#
################################################################################

abun_prod <- fread("output/tables/producer_abudance.tsv")
abun_salv <- fread("output/tables/salvager_abundance.tsv")

abun <- rbind(abun_prod, abun_salv[, .(mg.id, disease, Abundance, Mean, type)])
abun$disease <- as.factor(abun$disease)
abun$disease <- factor(abun$disease, levels = c("Control", "CD", "UC"))
abun$type <- as.factor(abun$type)
abun$type <- factor(abun$type, levels = c("Salvager", "Producer"), labels = c("Indole salvager", "Indole producer"))

salv_test <- fread("output/stat_adjusted/salvager_test.tsv")
salv_test <- salv_test %>%
  mutate(group1 = recode(group1, "Control" ="Con")) %>%
  mutate(group2 = recode(group2, "Control" = "Con"))
salv_signif_list <- lapply(1:nrow(salv_test), function(i) c(salv_test$group1[i], salv_test$group2[i]))
salv_annotations_list <- salv_test$signif

prod_test <- fread("output/stat_adjusted/producer_test.tsv")
prod_test <- prod_test %>%
  mutate(group1 = recode(group1, "Control" ="Con")) %>%
  mutate(group2 = recode(group2, "Control" = "Con"))
prod_signif_list <- lapply(1:nrow(prod_test), function(i) c(prod_test$group1[i], prod_test$group2[i]))
prod_annotations_list <- prod_test$signif

abun <- abun %>%
  mutate(disease = recode(disease, "Control" ="Con"))

is_ip_abun <- ggplot(abun, aes(disease, Abundance))+
  geom_boxplot(outlier.shape = 1, linewidth = 0.4)+
  scale_y_continuous(labels = function(x) x*100, limits = c(0, 0.89))+
  facet_wrap(~ type)+
  geom_signif(data = abun[abun$type == "Indole salvager",],
              xmin = "Con",
              xmax = "CD",
              annotations = "*",
              y_position = c(0.75),
              tip_length = 0.02, size = 0.3, textsize = 5, vjust = 0.5)+
  geom_signif(data = abun[abun$type == "Indole salvager",],
              xmin = c("CD", "Con"),
              xmax = c("UC", "UC"),
              annotations = c("ns", "ns"),
              y_position = c(0.8, 0.85),
              tip_length = 0.02, size = 0.3, textsize = 3)+
  geom_signif(data = abun[abun$type == "Indole producer",],
              comparisons = prod_signif_list,
              annotations = prod_annotations_list,
              y_position = c(0.715, 0.765, 0.815),
              tip_length = 0.02, size = 0.3, textsize = 3)+
  labs(fill = NULL, x = NULL, y= "**Total relative abundance** [%]")+
  theme_classic()+
  theme(panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8),
        axis.ticks.x = element_line(linewidth = 0.3),
        axis.ticks.y = element_line(linewidth = 0.3),
        axis.title.y = element_markdown(size = 8),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"),
        legend.position = "none")

ggsave("output/plots/salvager_producer_total_abun_boxplot.png", is_ip_abun, width = 15, height = 6.5, units = "cm")

#######################################################################
#--------------- Indol salvager number above/below 0.05 --------------#
#######################################################################

salv <- fread("output/tables/salvager_abundance.tsv")

n_salv_01 <- salv[, .(mg.id, disease, n_01)]
colnames(n_salv_01)[3] <- "n"
n_salv_01[, abun_co := "1"]
n_salv_005 <- salv[, .(mg.id, disease, n_005)]
colnames(n_salv_005)[3] <- "n"
n_salv_005[, abun_co := "0.5"]

n_salv <- rbind(n_salv_005, n_salv_01)

n_salv$abun_co <- as.factor(n_salv$abun_co)
n_salv$abun_co <- factor(n_salv$abun_co, levels = c("1", "0.5"))

n_salv$disease <- as.factor(n_salv$disease)
n_salv$disease <- factor(n_salv$disease, levels = c("Control", "CD", "UC"))

n_test <- fread("output/tables/count_salvager_test.tsv")
n_test[, group1 := "1"]
n_test[, group2 := "0.5"]
n_test[, signif := ifelse(n_test$pval < 0.05, "*", "ns")]
n_test$disease <- as.factor(n_test$disease)
n_test$disease <- factor(n_test$disease, levels = c("Control", "CD", "UC"))

n_salv <- n_salv %>% 
  mutate(disease = recode(disease, "Control" = "Con"))
n_test <- n_test %>%
  mutate(disease = recode(disease, "Control" = "Con"))

is_n <- ggplot(n_salv, aes(abun_co, n))+
  geom_boxplot(outlier.shape = 1, linewidth = 0.4)+
  scale_y_continuous(limits = c(0,20))+
  labs(fill = NULL, x = "**Abundance cut-off** [%]", y= "**Indole salvager** [n]")+
  facet_wrap(~ disease)+
  geom_signif(data = n_test, aes(xmin = group1, xmax = group2, annotations = signif, y_position = 19),
              textsize = 4.5, vjust = 0.4, size = 0.3, tip_length = 0.02,  manual = TRUE) +
  theme_classic()+
  theme(panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.text = element_text(size = 8),
        axis.ticks = element_line(linewidth = 0.3),
        axis.title.x = element_markdown(size = 8),
        axis.title.y = element_markdown(size = 8),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"),
        legend.position = "none")

ggsave("output/plots/salvager_count_boxplot.png", is_n, width = 15, height = 6.5, units = "cm")

#############################################################################
#--------------- Spearman Korrelation Salvager ~ aplha-div -----------------#
#############################################################################

salvager_ad <- fread("output/tables/spearman_salvagager_abun_adiv.tsv")

salvager_ad$disease <- as.factor(salvager_ad$disease)
salvager_ad$disease <- factor(salvager_ad$disease, levels = c("Control", "CD", "UC"))

spear <- fread("output/stat_adjusted/partial_cor_is_ad.tsv")
spear[, label := sprintf("*&rho;* = %.3f<br>%s", rho, fifelse( pval < 0.0001, "p < 0.001", sprintf("p = %.4f", pval)))]
spear$disease <- as.factor(spear$disease)
spear$disease <- factor(spear$disease, levels = c("Control", "CD", "UC"))

salvager_ad <- salvager_ad %>%
  mutate(disease = recode(disease, "Control" = "Con"))

spear <- spear %>%
  mutate(disease = recode(disease, "Control" = "Con"))

IS_ad <- ggplot(salvager_ad, aes(shannon, Abundance))+
  geom_point(shape = 21, size = 0.7, stroke = 0.4, color = "grey30")+
  geom_smooth(method = loess, linewidth = 0.3, color = "grey10")+
  scale_size_area(guide = "none")+
  scale_y_continuous(labels = function(x) x*100)+
  facet_grid(~disease)+
  ggtext::geom_richtext(data = spear, aes(x = 3.45, y = 0.5, label = label), hjust = -0.1,  size = 2.5,
                        fill = NA, label.color = NA, inherit.aes = FALSE)+
  labs(x = "**Shannon index**", y = "**Indole salvager abundance** [%]")+
  theme_classic()+
  theme(panel.grid.major = element_line(color = "grey95", linewidth = 0.3),
        panel.grid.minor = element_line(color = "grey95", linewidth = 0.3),
        panel.border = element_rect(linewidth = 0.3, color="black"),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 8),
        axis.title.x = element_markdown(size = 8),
        axis.title.y = element_markdown(size = 8),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"))

ggsave("output/plots/salvager_shannon_spearmancor_col.png", IS_ad, width = 15, height = 6.5, units = "cm", dpi = 600)

############################################################################
#--------- Correlation prevalence ~ abundance / Neutral theory ------------#
############################################################################

dt <- fread("output/tables/prevalence_abundance.tsv")
dt$disease <- as.factor(dt$disease)
dt$disease <- factor(dt$disease, levels = c("Control", "CD", "UC"))

dt <- dt %>%
  mutate(disease = recode(disease, "Control" = "Con"))

prev_abun <- ggplot(dt, aes(abundance * 100, prevalence, color = is_salvager))+
  geom_point(shape = 21, size = 0.7, stroke = 0.4)+
  geom_smooth(method = loess, linewidth = 0.3, color = "grey10")+
  scale_x_log10(labels = scales::label_log())+ 
  scale_y_continuous(labels = function(x) x*100)+
  scale_colour_manual(
    values = c(`TRUE` = "red", `FALSE` = "grey30"),
    breaks = "TRUE",
    labels = "Indole salvagers",
    name = NULL)+
  facet_wrap(~ disease)+
  labs(x = "**Mean relative abundance** [%, log<sub>10</sub>]", y = "**Prevalence** [%]")+
  theme_classic()+
  theme(legend.text = element_text(size = 8), legend.position = "bottom", legend.box.spacing = unit(-1, "pt"),
        panel.grid.major = element_line(color = "grey95", linewidth = 0.3),
        panel.grid.minor = element_line(color = "grey95", linewidth = 0.3),
        panel.border = element_rect(linewidth = 0.3, color="black"),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 8),
        axis.title.x = element_markdown(size = 8),
        axis.title.y = element_markdown(size = 8),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"))

ggsave("output/plots/prevalence_abundance_correlation.png", prev_abun, width = 16, height = 7, units = "cm")

##############################################################################
# ---------------- Indole cross-feeding Con, CD, UC 1% vs. 0.5% -------------#
##############################################################################

dt_cf <- fread("output/tables/crossfeeding_scen0.tsv")
dt_cf$abun_co <- as.factor(dt_cf$abun_co)
dt_cf$abun_co <- factor(dt_cf$abun_co, levels = c("1", "0.5"))
dt_cf$disease <- as.factor(dt_cf$disease)
dt_cf$disease <- factor(dt_cf$disease, levels = c("Control", "CD", "UC"))

dt_cf <- dt_cf %>%
  mutate(disease = recode(disease, "Control" = "Con"))

n <- dt_cf[cf == TRUE] %>%
  group_by(disease, abun_co) %>%
  tally()

# Comparison per ACO, including samples with indole cross-feeding in the 
# respective simulation.

dodge_w <- 0.8
cf_kw <- ggplot(dt_cf[cf == TRUE], aes(abun_co, crossfeeding, fill = disease))+
  geom_boxplot(outlier.shape = 21, linewidth = 0.4, outlier.size = 1,
               position = position_dodge(width = dodge_w))+
  geom_text(data = n, aes(x = abun_co, Inf, label = paste0("n = ",n)),
            position = position_dodge(width = dodge_w),
            vjust = c(20.0,21.5,23.3,23.3,20.5,22.0),
            size = 7, size.unit = "pt")+
  scale_y_continuous()+
  scale_fill_manual(values = dis_cols)+
  geom_signif(y_position = c(0.037),
              xmin = c(0.75), xmax = c(0.995),
              annotation = c("*"),
              size = 0.3, tip_length = 0.02, textsize = 4.5, vjust = 0.5)+
  geom_signif(y_position = c(0.039, 0.042, 0.037, 0.039, 0.042),
              xmin = c(1.005, 0.75, 1.75, 2.005, 1.75),
              xmax = c(1.25, 1.25, 1.995, 2.25, 2.25),
              annotation = c("ns", "ns", "ns", "ns", "ns"),
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  labs(x = "**Abundance cut-off** [%]",
       y = "**Normalized indole cross-feeding flux**<br>[mmol*gDW⁻¹]", fill = NULL,
       subtitle = "Including samples with indole cross-feeding in the respective simulation.")+
  theme_classic()+
  theme(panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8),
        axis.ticks.x = element_line(linewidth = 0.3),
        axis.ticks.y = element_line(linewidth = 0.3),
        axis.title.x = element_markdown(size = 8),
        axis.title.y = element_markdown(size = 8),
        plot.subtitle = element_markdown(size = 8),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"),
        legend.position = "right")

ggsave("output/plots/crossfeeding_abunCo_group.png", cf_kw, width = 16, height = 6.5, units = "cm")


# Comparison per group, including only samples with indole cross-feeding in both simulations

dt_wx <- dt_cf[, .SD[all(cf)], by = mg.id]
dt_wx <- dt_wx %>%
  mutate(disease = recode(disease, "Con" = "**Con**<br>(n = 36)",
                          "CD" = "**CD**<br>(n = 48)",
                          "UC" = "**UC**<br>(n = 43)"))
dt_wx$abun_co <- factor(dt_wx$abun_co, levels = c("1", "0.5"))

cf_wx <- ggplot(dt_wx, aes(abun_co, crossfeeding))+
  geom_boxplot(outlier.shape = 21, linewidth = 0.4, outlier.size = 1, fill = "grey80")+
  facet_wrap(~disease)+
  scale_y_continuous(limits = c(0, 0.038))+
  geom_signif(data = dt_wx[dt_wx$disease == "**CD**<br>(n = 48)"],
              y_position = c(0.037),
              xmin = c(1), xmax = c(2),
              annotation = c("*"),
              size = 0.3, tip_length = 0.02, textsize = 4.5, vjust = 0.5)+
  geom_signif(data = dt_wx[dt_wx$disease == "**Con**<br>(n = 36)"],
              y_position = c(0.037),
              xmin = c(1), xmax = c(2),
              annotation = c("ns"),
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  geom_signif(data = dt_wx[dt_wx$disease == "**UC**<br>(n = 43)"],
              y_position = c(0.037),
              xmin = c(1), xmax = c(2),
              annotation = c("ns"),
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  labs(x = "**Abundance cut-off** [%]",
       y = "**Normalized indole cross-feeding flux**<br>[mmol*gDW⁻¹]",
       fill = NULL,
       subtitle = "Including only samples with indole cross-feeding in both<br>simulations.")+
  theme_classic()+
  theme(panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8),
        axis.ticks.x = element_line(linewidth = 0.3),
        axis.ticks.y = element_line(linewidth = 0.3),
        axis.title.x = element_markdown(size = 8),
        axis.title.y = element_markdown(size = 8),
        plot.subtitle = element_markdown(size = 8),
        strip.text = element_markdown(size = 8),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"),
        legend.position = "none")
ggsave("output/plots/crossfeeding_wx.png", cf_wx, width = 10, height = 6.5, units = "cm")

###############################################################################
#----------------- Number of samples with crossfeeding (prevalence) ----------#
###############################################################################

dt_cf <- fread("output/tables/crossfeeding_scen0.tsv")
dt_cf <- fread("output/tables/icf_prevalence_ci.tsv")
dt_cf$abun_co <- as.factor(dt_cf$abun_co)
dt_cf$abun_co <- factor(dt_cf$abun_co, levels = c("1", "0.5"))
dt_cf$disease <- as.factor(dt_cf$disease)
dt_cf$disease <- factor(dt_cf$disease, levels = c("Control", "CD", "UC"))
dt_cf <- dt_cf %>% 
  mutate(disease = recode(disease, "Control" = "Con"))

p_prop <- ggplot(dt_cf, aes(abun_co, prevalence, fill = disease))+
  geom_col(position = "dodge2")+
  scale_fill_manual(values = dis_cols)+
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), position = position_dodge(0.9), width = 0.2, linewidth = 0.3)+
  geom_text(aes(y = ci_high + 5, label = paste0(n_cf, "/", n)), position = position_dodge(0.9), size = 2)+
  scale_y_continuous(breaks = c(0,25,50,75,100))+
  geom_signif(y_position = c(126, 135, 144), xmin = c(0.7, 1, 1.3), xmax = c(1.7, 2, 2.3), annotation = c("*", "*", "*"), size = 0.3, tip_length = 0.03, textsize = 4.5, vjust = 0.5)+
  geom_signif(y_position = c(088, 092, 099), xmin = c(0.7, 1.005, 0.7), xmax = c(0.995, 1.3, 1.3), annotation = c("ns", "ns", "ns"), size = 0.3, tip_length = 0.03, textsize = 2.7)+
  geom_signif(y_position = c(109, 113, 120), xmin = c(1.7, 2.005, 1.7), xmax = c(1.995, 2.3, 2.3), annotation = c("ns", "ns", "ns"), size = 0.3, tip_length = 0.03, textsize = 2.7)+
  labs(x = "**Abundance cut-off** [%]", y = "**Indole cross-feeding prevalence** [%]", fill = NULL)+
  theme_classic()+
  theme(panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8),
        axis.ticks.x = element_line(linewidth = 0.3),
        axis.ticks.y = element_line(linewidth = 0.3),
        axis.title.x = element_markdown(size = 8),
        axis.title.y = element_markdown(size = 8),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"),
        legend.position = "none",
        legend.text = element_text(size = 8),
        legend.key.height = unit(2, "mm"),
        legend.key.width = unit(2, "mm"))

ggsave("output/plots/percentage_samples_crossfeeding.png", p_prop, width = 6, height = 6.5, units = "cm")

#####################################################################################
#-------------------- Correlation IS abundance / crossfeeding ----------------------#
#####################################################################################

abun_salv <- fread("output/tables/salvager_abundance.tsv")
dt_cf <- fread("output/tables/crossfeeding_scen0.tsv")
spear <- fread("output/stat_adjusted/partial_cor_IS_ICF.tsv")

dt <- merge(dt_cf, abun_salv[, .(mg.id, Abundance)], by = "mg.id", all.x = TRUE)

dt$abun_co <- as.factor(dt$abun_co)
dt$abun_co <- factor(dt$abun_co, levels = c("1", "0.5"))
dt$disease <- as.factor(dt$disease)
dt$disease <- factor(dt$disease, levels = c("Control", "CD", "UC"))

spear[, label := sprintf("*&rho;* = %.3f<br>%s", rho, fifelse( pval < 0.0001, "p < 0.0001", sprintf("p = %.4f", pval)))]
spear$disease <- as.factor(spear$disease)
spear$disease <- factor(spear$disease, levels = c("Control", "CD", "UC"))
spear$abun_co <- as.factor(spear$abun_co)
spear$abun_co <- factor(spear$abun_co, levels = c("1", "0.5"))

dt <- dt %>%
  mutate(disease = recode(disease, "Control" = "Con"))
spear <- spear %>%
  mutate(disease = recode(disease, "Control" = "Con"))

cor <- ggplot(dt, aes(Abundance, crossfeeding))+
  geom_point(shape = 21, size = 0.7, stroke = 0.4, color = "grey30")+
  geom_smooth(method = loess, linewidth = 0.3, color = "grey10")+
  scale_size_area(guide = "none")+
  scale_x_continuous(labels = function(x) x*100)+
  scale_y_continuous(sec.axis = sec_axis(~ . ,name = "**Abundance cut-off** [%]", breaks = NULL, labels = NULL))+
  facet_grid(abun_co ~ disease)+
  ggtext::geom_richtext(data = spear, aes(x = -Inf, y = Inf, label = label), hjust = -0.1, vjust = 1, size = 2.5,
                        fill = NA, label.color = NA, inherit.aes = FALSE)+
  labs(x = "**Indole salvager abundance** [%]", y = "**Normalized indole cross-feeding flux**<br>[mmol*gDW⁻¹]")+
  theme_classic()+
  theme(panel.grid.major = element_line(color = "grey95", linewidth = 0.3),
        panel.grid.minor = element_line(color = "grey95", linewidth = 0.3),
        panel.border = element_rect(linewidth = 0.3, color="black"),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 8),
        axis.title.x = element_markdown(size = 8),
        axis.title.y.left = element_markdown(size = 8),
        axis.title.y.right = element_markdown(size = 8),
        strip.text.x = element_text(size = 8, face = "bold"),
        strip.text.y = element_text(size = 8, angle = 0, face = "bold"),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"),
  )

ggsave("output/plots/correlation_is_icf.png", cor, width = 16, height = 6.5, units = "cm")


################################################################################
#------------------- SCFA production ------------------------------------------#
################################################################################

scfa <- fread("output/tables/scfa_production.tsv")
scfa$disease <- as.factor(scfa$disease)
scfa$disease <- factor(scfa$disease, levels = c("Control", "CD", "UC"))

scfa <- scfa %>%
  mutate(disease = recode(disease, "Control" = "Con"))
scfa$react_name <- as.factor(scfa$react_name)

# Normalized production flux

scales <- list(scale_y_continuous(limits = c(0, 45)), 
               scale_y_continuous(limits = c(0, 15.5)), 
               scale_y_continuous(limits = c(0, 2.1)))

scfa_pl <- ggplot(scfa[norm_flux > 0], aes(disease, norm_flux))+
  geom_boxplot(outlier.shape = 21, linewidth = 0.4)+
  facet_wrap(~ react_name, scales = "free_y")+
  facetted_pos_scales(y = scales)+
  geom_signif(data = scfa[scfa$react_name == "Butyrate"],
              xmin = c("Con", "Con"),
              xmax = c("UC", "CD"),
              y_position = c(15, 13),
              annotation = c("*", "*"),
              size = 0.3, tip_length = 0.02, textsize = 4.5, vjust = 0.5)+
  geom_signif(data = scfa[scfa$react_name == "Butyrate"],
              xmin = "CD",
              xmax = "UC",
              y_position =  14,
              annotation = "ns",
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  geom_signif(data = scfa[scfa$react_name == "Acetate"],
              xmin = c("Con", "Con", "CD"),
              xmax = c("UC", "CD", "UC"),
              y_position = c(43, 37, 40),
              annotation = c("ns", "ns", "ns"),
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  geom_signif(data = scfa[scfa$react_name == "Propionate"],
              xmin = c("Con", "Con", "CD"),
              xmax = c("UC", "CD", "UC"),
              y_position = c(2, 1.7, 1.85),
              annotation = c("ns", "ns", "ns"),
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  labs(x = NULL, y = "**Normalized production flux**<br>[mmol*gDW⁻¹]")+
  theme_classic()+
  theme(panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8),
        axis.ticks.x = element_line(linewidth = 0.3),
        axis.ticks.y = element_line(linewidth = 0.3),
        axis.title.x = element_markdown(size = 8),
        axis.title.y = element_markdown(size = 8),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"),
        legend.text = element_text(size = 8),
        legend.key.height = unit(2, "mm"),
        legend.key.width = unit(3, "mm"))

ggsave("output/plots/scfa_production.png", scfa_pl, width = 16, height = 6, units = "cm")


# production prevalence

scfa_prev <- fread("output/tables/scfa_prevalence.tsv")

scfa_prev$disease <- as.factor(scfa_prev$disease)
scfa_prev$disease <- factor(scfa_prev$disease, levels = c("Control", "CD", "UC"))

scfa_prev <- scfa_prev %>%
  mutate(disease = recode(disease, "Control" = "Con"))
scfa_prev$react_name <- as.factor(scfa_prev$react_name)

# Significance from output/stat_adjusted/scfa_prevalence_test_*.tsv
# (global LR test only significant for butyrate; pairwise padj: CD-Con *, CD-UC ns, Con-UC ns)
scfa_prev_pl <- ggplot(scfa_prev, aes(disease, prevalence))+
  geom_col(width = 0.7, fill = "white", colour = "black", linewidth = 0.4)+
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.2, linewidth = 0.3)+
  geom_text(aes(y = ci_high + 5, label = paste0(n_producing, "/", n)), size = 3)+
  facet_wrap(~ react_name)+
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 140), expand = c(0, 0))+
  geom_signif(data = scfa_prev[scfa_prev$react_name == "Butyrate"],
              xmin = "Con", xmax = "CD", y_position = 114, annotation = "*",
              size = 0.3, tip_length = 0.02, textsize = 4.5, vjust = 0.5)+
  geom_signif(data = scfa_prev[scfa_prev$react_name == "Butyrate"],
              xmin = c("CD", "Con"), xmax = c("UC", "UC"),
              y_position = c(122, 130), annotation = c("ns", "ns"),
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  geom_signif(data = scfa_prev[scfa_prev$react_name == "Acetate"],
              xmin = c("Con", "CD", "Con"), xmax = c("CD", "UC", "UC"),
              y_position = c(114, 122, 130), annotation = c("ns", "ns", "ns"),
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  geom_signif(data = scfa_prev[scfa_prev$react_name == "Propionate"],
              xmin = c("Con", "CD", "Con"), xmax = c("CD", "UC", "UC"),
              y_position = c(48, 56, 64), annotation = c("ns", "ns", "ns"),
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  labs(x = NULL, y = "**Production prevalence** [%]")+
  theme_classic()+
  theme(panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8),
        axis.ticks.x = element_line(linewidth = 0.3),
        axis.ticks.y = element_line(linewidth = 0.3),
        axis.title.x = element_markdown(size = 8),
        axis.title.y = element_markdown(size = 8),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"),
        legend.text = element_text(size = 8),
        legend.key.height = unit(2, "mm"),
        legend.key.width = unit(3, "mm"),
        legend.position = "none")

ggsave("output/plots/scfa_prevalence.png", scfa_prev_pl, width = 16, height = 6, units = "cm")

##########################################################################################
#--------- Boxplot IPA, IAA, ILA Producer Abundance -------------------------------------#
##########################################################################################

ipa <- fread("output/tables/ipa_producer_abundance.tsv")
iaa <- fread("output/tables/iaa_producer_abundance.tsv")
ila <- fread("output/tables/ila_producer_abundance.tsv")

id_prod <- rbind(ipa, iaa, ila)
id_prod$disease <- as.factor(id_prod$disease)
id_prod$disease <- factor(id_prod$disease, levels = c("Control", "CD", "UC"))
id_prod <-  id_prod %>%
  mutate(type = recode(type, "IPA Producer" = "IPAP",
                       "IAA Producer" = "IAAP",
                       "ILA Producer" = "ILAP")) %>%
  mutate(disease = recode(disease, "Control" = "Con"))

id <- ggplot(id_prod, aes(disease, Abundance))+
  geom_boxplot(outlier.shape = 21, linewidth = 0.4)+
  scale_y_continuous(labels = function(x) x*100, limits = c(0, 1.25), breaks = seq(0,1,0.2))+
  geom_signif(data = id_prod[id_prod$type == "IPAP"],
              xmin = c("Con", "Con"),
              xmax = c("UC", "CD"),
              y_position = c(1.09, 0.98),
              annotation = c("*", "*"),
              size = 0.3, tip_length = 0.02, textsize = 4.5, vjust = 0.5)+
  geom_signif(data = id_prod[id_prod$type == "IPAP"],
              xmin = "CD",
              xmax = "UC",
              y_position =  1.02,
              annotation = "ns",
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  geom_signif(data = id_prod[id_prod$type == "IAAP"],
              xmin = c("Con", "CD"),
              xmax = c("CD", "UC"),
              y_position = c(1.08, 1.14),
              annotation = c("*", "*"),
              size = 0.3, tip_length = 0.02, textsize = 4.5, vjust = 0.5)+
  geom_signif(data = id_prod[id_prod$type == "IAAP"],
              xmin = "Con",
              xmax = "UC",
              y_position =  1.22,
              annotation = "ns",
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  geom_signif(data = id_prod[id_prod$type == "ILAP"],
              xmin = c("Con", "CD", "Con"),
              xmax = c("CD", "UC", "UC"),
              y_position = c(1.08, 1.14, 1.22),
              annotation = c("ns", "ns", "ns"),
              size = 0.3, tip_length = 0.02, textsize = 2.7)+
  facet_wrap(~type)+
  labs(x = NULL, y = "**Abundance** [%]")+
  theme_classic()+
  theme(panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8),
        axis.ticks.x = element_line(linewidth = 0.3),
        axis.ticks.y = element_line(linewidth = 0.3),
        axis.title.x = element_markdown(size = 8),
        axis.title.y = element_markdown(size = 8),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"),
        legend.text = element_text(size = 8),
        legend.key.height = unit(4, "mm"),
        legend.key.width = unit(4, "mm"))

ggsave("output/plots/id_prod_abundance.png", id, width = 8, height = 6.5, units = "cm")

#####################################################################################
#------------ Boxplots indole salvager / indole derivate producer ratio ------------#
#####################################################################################

dt <- fread("output/tables/ratio_salvager_id_producer.tsv")
dt$disease <- as.factor(dt$disease)
dt$disease <- factor(dt$disease, levels = c("Control", "CD", "UC"))
dt <- dt %>%
  mutate(type = recode(type, "Indole salvager/iaa producer" = "IS / IAAP",
                      "Indole salvager/ila producer" = "IS / ILAP",
                      "Indole salvager/ipa producer" = "IS / IPAP")) %>%
  mutate(disease = recode(disease, "Control" = "Con"))


ratio <- ggplot(dt, aes(disease, ratio))+
  geom_boxplot(outlier.shape = 21, linewidth = 0.4)+
  coord_transform(y = "sqrt", ylim = c(0, 3.3))+
  scale_y_continuous(breaks = c(0, 0.1, 0.5, 1, 2, 3, 4, 5))+
  geom_signif(data = dt[dt$type == "IS / IPAP"],
              xmin = c("Con", "Con", "CD"), xmax = c("UC", "CD", "UC"),
              y_position = c(3.2,2.5,2.8),
              annotations = c("ns", "ns", "ns"),
              size = 0.3, tip_length = 0.012, textsize = 2.7)+
  geom_signif(data = dt[dt$type == "IS / ILAP"],
              xmin = "Con", xmax = "UC",
              y_position = 2.8,
              annotations = "ns",
              size = 0.3, tip_length = 0.01, textsize = 2.7)+
  geom_signif(data = dt[dt$type == "IS / ILAP"],
              xmin = c("Con", "CD"), xmax = c("CD","UC"),
              y_position = c(2.1,2.4),
              annotations = c("*","*"),
              size = 0.3, tip_length = 0.01, textsize = 4.5,  vjust = 0.5)+
  geom_signif(data = dt[dt$type == "IS / IAAP"],
              xmin = "Con", xmax = "UC",
              y_position = 1.4,
              annotations = "ns",
              size = 0.3, tip_length = 0.008, textsize = 2.7)+
  geom_signif(data = dt[dt$type == "IS / IAAP"],
              xmin = c("Con", "CD"), xmax = c("CD","UC"),
              y_position = c(0.95,1.15),
              annotations = c("*", "*"),
              size = 0.3, tip_length = 0.008, textsize = 4.5,  vjust = 0.5)+
  facet_wrap(~type)+
  labs(x = NULL, y = "**Ratio**")+
  theme_classic()+
  theme(panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
        axis.line = element_line(linewidth = 0.3),
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8),
        axis.ticks.x = element_line(linewidth = 0.3),
        axis.ticks.y = element_line(linewidth = 0.3),
        axis.title.x = element_markdown(size = 8),
        axis.title.y = element_markdown(size = 8),
        strip.text = element_text(size = 8, face = "bold"),
        strip.background = element_rect(linewidth = 0 ,fill = "grey90"))

ggsave("output/plots/ratio_is_id_prod_boxplot.png", ratio, width =8, height = 6.5, units = "cm")

