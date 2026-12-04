# INDOLE PRODUCER ANALYSIS
# identified by presence of tryptophanase (rxn00473)

library(qs2)
library(cobrar)
library(cobrarCPLEX)
library(data.table)

COBRAR_SETTINGS("SOLVER","cplex")

models <- qs_read("data/models.qs2")
mic <- as.data.table(read.table("data/mic.table"), keep.rownames = "mg.id")
meta <- fread("data/meta.tsv")

target_pattern <- "rxn00473"

indole_producer <- names(models)[sapply(models, function(m) any(
  grepl(target_pattern, m@react_id)))]

################################################################################
##
## Producer abundance
################################################################################

prod_abun <- as.data.table(melt(
  mic[, c("mg.id", indole_producer), with = FALSE],
  id.vars = "mg.id",
  variable.name = "cluster",
  value.name = "abundance"
))

prod_abun <- merge(prod_abun, meta[, .(mg.id, disease)], by = "mg.id", 
                   all.x = TRUE)

dt_prod_abun <- prod_abun[, .(Abundance = sum(abundance), Mean = mean(abundance)),
                          by = .(mg.id, disease)]
dt_prod_abun[, type := "Producer"]

fwrite(dt_prod_abun, file = "output/tables/producer_abudance.tsv", sep ="\t")

prod_mean <- dt_prod_abun[, .(total_mean = mean(Abundance), 
                              total_sd = sd(Abundance),
                              mean_mean = mean(Mean), mean_sd = sd(Mean)), 
                          by = "disease"]
fwrite(prod_mean, file = "output/tables/indole_producer_abundance_mean_sd.tsv", 
       sep ="\t")
