# ANALYSIS OF INDOLE CROSS-FEEDING (covariate-adjusted copy):
# cross-feeding calculation for all scenarios
# sensitivity towards adjustment of trp uptake costs, pFBA coefficient and
# coupling constraints
# Community simulations using different scenarios performed with CoM.R
# The group comparison per abundance cut-off (ACO) is adjusted for Age, 
# Mesalamine, Steroids and Immunosuppresants as in statistic_adjusted.R

library(data.table)
library(car)
library(sandwich)

meta <- fread("data/meta.tsv")
all_ids <- unique(meta$mg.id)

dir.create("output/stat_adjusted", recursive = TRUE, showWarnings = FALSE)
out <- function(name) file.path("output/stat_adjusted", name)

##---------- covariates and helper functions (as in statistic_adjusted.R) ----##

covars <- c("Age", "Mesalamine", "Steroids", "Immunosuppresants")
meds <- c("Mesalamine", "Steroids", "Immunosuppresants")

# Missing medication is counted as "No" (controls: no IBD medication)
meta_cov <- meta[, c("mg.id", covars), with = FALSE]
for (m in meds){
  meta_cov[is.na(get(m)) | get(m) == "", (m) := "No"]
  meta_cov[, (m) := factor(get(m), levels = c("No", "Yes"))]
}
meta_cov <- meta_cov[complete.cases(meta_cov)]

add_covars <- function(dt){
  dt <- as.data.table(dt)
  drop <- intersect(covars, names(dt))
  if (length(drop) > 0) dt <- dt[, !drop, with = FALSE]
  merge(dt, meta_cov, by = "mg.id")
}

# Covariates that vary in the given data
active_covars <- function(dt){
  covars[vapply(covars, function(v) uniqueN(dt[[v]]) > 1, logical(1))]
}

adj_formula <- function(y, dt, group = "disease"){
  reformulate(c(active_covars(dt), group), response = y)
}

# Pairwise group differences adjusted for the covariates in the model
# (estimate = group1 - group2 on the rank scale)
pairwise_contrasts <- function(fit, V = vcov(fit), group = "disease",
                               df = fit$df.residual){
  lv <- fit$xlevels[[group]]
  b <- coef(fit)
  level_vec <- function(l){
    L <- setNames(numeric(length(b)), names(b))
    nm <- paste0(group, l)
    if (nm %in% names(b)) L[nm] <- 1
    L
  }
  res <- rbindlist(lapply(combn(lv, 2, simplify = FALSE), function(p){
    L <- level_vec(p[1]) - level_vec(p[2])
    est <- sum(L * b)
    se <- sqrt(drop(t(L) %*% V %*% L))
    stat <- est / se
    data.table(group1 = p[1], group2 = p[2], estimate = est, se = se,
               statistic = stat, df = df, pval = 2 * pt(-abs(stat), df))
  }))
  res[, padj := p.adjust(pval, method = "BH")]
  res[, signif := ifelse(padj < 0.05, "*", "ns")]
  res
}

# Rank-based ANCOVA (type II). Effect sizes: partial eta squared (global),
# r = t / sqrt(t^2 + df) (pairwise)
adj_rank_test <- function(dt, y, group = "disease"){
  dt <- add_covars(dt)
  dt[[group]] <- droplevels(as.factor(dt[[group]]))
  dt[["y_rank"]] <- frank(dt[[y]])
  fit <- lm(adj_formula("y_rank", dt, group), data = dt)
  levene_p <- leveneTest(resid(fit), dt[[group]])[1, "Pr(>F)"]
  hc3 <- levene_p < 0.05
  V <- if (hc3) vcovHC(fit, type = "HC3") else vcov(fit)
  tab <- if (hc3) suppressMessages(Anova(fit, type = 2, vcov. = V)) else
    Anova(fit, type = 2)
  f_col <- grep("^F", colnames(tab), value = TRUE)[1]
  f <- tab[group, f_col]
  df1 <- tab[group, "Df"]
  global <- data.table(statistic = f, df1 = df1, df2 = fit$df.residual,
                       pval = tab[group, "Pr(>F)"],
                       partial_eta2 = f * df1 / (f * df1 + fit$df.residual),
                       n = nrow(dt), levene_p = levene_p,
                       se = ifelse(hc3, "HC3", "classic"),
                       covariates = paste(active_covars(dt), collapse = ", "))
  pairwise <- pairwise_contrasts(fit, V = V, group = group)
  pairwise[, r := statistic / sqrt(statistic^2 + df)]
  pairwise[, se_type := ifelse(hc3, "HC3", "classic")]
  list(global = global, pairwise = pairwise)
}

# Effect size of the paired Wilcoxon signed-rank test: matched-pairs
# rank-biserial correlation (positive: x > y)
rank_biserial <- function(V, x, y){
  n <- sum(x - y != 0)
  2 * V / (n * (n + 1) / 2) - 1
}

##---------- scenario -------------##
scen <- c("scen0", "scen1", "scen2", "scen3", "scen4", "scen5")

global_all_res <- data.table()
pair_all_res <- data.table()
wilcox_all_res <- data.table()

for (i in unique(scen)){
  dt_01 <- fread(
    paste0("results/ICF_0.01/", i, "/all_samples_combined.tsv"))
  dt_005 <- fread(
    paste0("results/ICF_0.005/", i, "/all_samples_combined.tsv"))

  indole_cf_01 <- dt_01[grepl("cpd00359", react),
                        .(mg.id, name, flux_indole = flux, growth)]
  indole_cf_005 <- dt_005[grepl("cpd00359", react),
                          .(mg.id, name, flux_indole = flux, growth)]
  indole_cf_01 <- indole_cf_01[, norm_flux := flux_indole / growth ]
  indole_cf_005 <- indole_cf_005[, norm_flux := flux_indole / growth ]

  cf_per_sample_01 <- indole_cf_01[, .(
    sum_prod = sum(norm_flux[norm_flux > 0], na.rm=TRUE),
    sum_cons = abs(sum(norm_flux[norm_flux < 0], na.rm =TRUE))
  ), by = .(mg.id)]
  cf_per_sample_005 <- indole_cf_005[, .(
    sum_prod = sum(norm_flux[norm_flux > 0], na.rm=TRUE),
    sum_cons = abs(sum(norm_flux[norm_flux < 0], na.rm =TRUE))
  ), by = .(mg.id)]
  cf_per_sample_01[, crossfeeding := pmin(sum_prod, sum_cons)]
  cf_per_sample_005[, crossfeeding := pmin(sum_prod, sum_cons)]
  cf_per_sample_01[, abun_co := 1]
  cf_per_sample_005[, abun_co := 0.5]
  cf_per_sample_comb <- rbind(cf_per_sample_005, cf_per_sample_01)
  cf_per_sample_comb$abun_co <- as.factor(cf_per_sample_comb$abun_co)

  full_grid <- CJ(mg.id = all_ids,
                  abun_co = unique(cf_per_sample_comb$abun_co))

  dt_long <- merge(full_grid, cf_per_sample_comb, by = c("mg.id", "abun_co"),
                   all.x = TRUE)
  dt_long[is.na(crossfeeding), crossfeeding := 0]
  dt_long <- merge(dt_long, meta[, .(mg.id, disease)], by = "mg.id")
  dt_long[, cf := crossfeeding != 0]

  # write table with crossfeeding fluxes per sample for different scenarios
  fwrite(dt_long, file = paste0("output/tables/crossfeeding_", i,".tsv"),
         sep = "\t")

  # covariate-adjusted rank-based ANCOVA:
  # Con vs. CD vs. UC per abundance cut-off, cross-feeding samples only
  global_res <- list()
  pair_res <- list()
  for (h in unique(dt_long$abun_co)){
    sub <- dt_long[abun_co == h & cf == TRUE]
    sub$disease <- as.factor(sub$disease)
    if (uniqueN(sub$disease) > 1){
      res <- adj_rank_test(sub, "crossfeeding")
      grp_means <- sub[, .(mean_cf = mean(crossfeeding),
                           sd_cf = sd(crossfeeding), n_cf = .N),
                       by = disease]
      global_res[[as.character(h)]] <- cbind(abun_co = h, res$global,
                                             grp_means)
      if (res$global$pval < 0.05){
        dt_pair <- res$pairwise
        dt_pair[, `:=`(mean_g1 = grp_means$mean_cf[match(group1,
                                                          grp_means$disease)],
                       mean_g2 = grp_means$mean_cf[match(group2,
                                                          grp_means$disease)])]
        pair_res[[as.character(h)]] <- cbind(abun_co = h, dt_pair)
      }
    }
  }
  global_res <- rbindlist(global_res, fill = TRUE)
  global_res[, scen := i]
  global_all_res <- rbind(global_all_res, global_res, fill = TRUE)
  pair_res <- rbindlist(pair_res, fill = TRUE)
  if (nrow(pair_res) > 0) pair_res[, scen := i]
  pair_all_res <- rbind(pair_all_res, pair_res, fill = TRUE)

  # wilcoxon signed-rank test 0.5% vs. 1% ACO per group
  # (not adjusted: paired comparison within the same sample)
  wilcox_res <- list()
  for (k in unique(dt_long$disease)){
    wide <- dcast(dt_long[disease == k], mg.id ~ abun_co,
                  value.var = "crossfeeding")
    cn <- setdiff(colnames(wide), "mg.id")
    if (length(cn) == 2){
      keep <- wide[[cn[1]]] != 0 & wide[[cn[2]]] != 0
      x <- wide[[cn[1]]][keep]
      y <- wide[[cn[2]]][keep]
      wtest <- wilcox.test(x, y, paired = TRUE)
      wilcox_res[[k]] <- data.table(disease = k, group1 = cn[1],
                                    group2 = cn[2], v = wtest$statistic,
                                    n = sum(keep), pval = wtest$p.value,
                                    r_rb = rank_biserial(wtest$statistic, x, y),
                                    signif = ifelse(wtest$p.value < 0.05,
                                                    "*", "ns"),
                                    mean_co1 = mean(x), sd_co1 = sd(x),
                                    mean_co2 = mean(y), sd_co2 = sd(y))
      setnames(wilcox_res[[k]], c("mean_co1","mean_co2"), paste0("mean_", cn))
      setnames(wilcox_res[[k]], c("sd_co1","sd_co2"), paste0("sd_", cn))
    }
  }
  wilcox_res <- rbindlist(wilcox_res, fill = TRUE)
  wilcox_res[, scen := i]
  wilcox_all_res <- rbind(wilcox_all_res, wilcox_res, fill = TRUE)
}

fwrite(global_all_res, file = out("sensitivity_analysis_adj_global.tsv"),
       sep = "\t")
fwrite(pair_all_res, file = out("sensitivity_analysis_adj_pairwise.tsv"),
       sep = "\t")
fwrite(wilcox_all_res, file = out("sensitivity_analysis_WX.tsv"),
       sep = "\t")


# calculate indole cross-feeding prevalene per disease and abundance cut-off
# for standard scenario

dt_long <- fread("output/tables/crossfeeding_scen0.tsv")
cf_prev_prop <- dt_long[, .(prop = mean(cf)*100), by =c("disease", "abun_co")]

fwrite(cf_prev_prop, file = "output/tables/prevalence_ICF.tsv", sep = "\t")
