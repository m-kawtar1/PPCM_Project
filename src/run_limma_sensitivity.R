# Analyse de sensibilité : limma sans les échantillons à surveiller
library(limma)

sens <- function(expr_file, group_file, drop, prefix) {
  expr <- as.matrix(read.csv(expr_file, row.names = 1, check.names = FALSE))
  grp  <- read.csv(group_file, row.names = 1)
  expr <- expr[, !(colnames(expr) %in% drop)]
  group <- factor(grp[colnames(expr), "Condition"], levels = c("Donor", "DCM", "PPCM"))
  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  cm <- makeContrasts(PPCM_vs_DCM = PPCM - DCM, PPCM_vs_Donor = PPCM - Donor,
                      DCM_vs_Donor = DCM - Donor, levels = design)
  fit2 <- eBayes(contrasts.fit(lmFit(expr, design), cm))

  for (name in colnames(cm)) {
    res <- topTable(fit2, coef = name, number = Inf, sort.by = "none")
    res <- cbind(feature = rownames(res), res)
    write.csv(res, paste0("results/tables/limma_", prefix, "_sens_", name, ".csv"), row.names = FALSE)

    main  <- read.csv(paste0("results/tables/limma_", prefix, "_", name, ".csv"))
    s_new <- res$feature[!is.na(res$adj.P.Val) & res$adj.P.Val < 0.05]
    s_old <- main$feature[!is.na(main$adj.P.Val) & main$adj.P.Val < 0.05]
    cat(prefix, name, ": avant =", length(s_old),
        "| sans les échantillons à surveiller =", length(s_new),
        "| en commun =", length(intersect(s_old, s_new)), "\n")
  }
}

sens("data/processed/proteomics_for_limma.csv", "data/metadata/groups_proteomics.csv",
     c("Sample17", "Sample25", "Sample26"), "proteomics")
sens("data/processed/metabolomics_for_limma.csv", "data/metadata/groups_metabolomics.csv",
     c("Sample16", "Sample2"), "metabolomics")