# SCFA ANALYSIS
# production flux for the short-chain fatty acids acetate, butyrate and propionate

library(data.table)
library(dunn.test)
library(dplyr)

dt <- fread("results/ICF_0.01/scen0/all_samples_combined.tsv")

meta <- fread("data/meta.tsv")

scfa <- subset(dt,
               react == "EX_cpd00029_e0"
               | react == "EX_cpd00211_e0"
               | react == "EX_cpd00141_e0")

grid <- CJ(mg.id = unique(meta$mg.id), react = unique(scfa$react))

scfa_all <- merge(grid, scfa[, .(mg.id, react, react_name, flux, growth)], by = c("mg.id", "react"), all.x = TRUE)
scfa_all <- merge(scfa_all, meta[, .(mg.id, disease)], by = "mg.id")

scfa_all <- scfa_all[, norm_flux := flux / growth ]

scfa_all <- scfa_all %>%
  mutate(react_name = recode(react_name, "Acetate-e0 exchange" = "Acetate",
                             "Butyrate-e0 exchange" = "Butyrate",
                             "Propionate-e0 exchange" = "Propionate")) 
scfa_all <- scfa_all %>%
  mutate(react_name = ifelse(react == "EX_cpd00141_e0", "Propionate", react_name))


scfa_all[is.na(norm_flux)] <- 0

fwrite(scfa_all, file = "output/tables/scfa_production.tsv", sep ="\t")
