# Analyse différentielle avec limma (même méthode que les auteurs, sans ajustement sur l'âge)
library(limma)

run_limma <- function(expr_file, group_file, out_prefix) {
  expr <- as.matrix(read.csv(expr_file, row.names = 1, check.names = FALSE))
  grp  <- read.csv(group_file, row.names = 1)
  group <- factor(grp[colnames(expr), "Condition"], levels = c("Donor", "DCM", "PPCM"))

  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)

  contrasts <- makeContrasts(
    PPCM_vs_DCM   = PPCM - DCM,
    PPCM_vs_Donor = PPCM - Donor,
    DCM_vs_Donor  = DCM - Donor,
    levels = design
  )

  fit  <- lmFit(expr, design)
  fit2 <- eBayes(contrasts.fit(fit, contrasts))

  for (name in colnames(contrasts)) {
    res <- topTable(fit2, coef = name, number = Inf, sort.by = "none", adjust.method = "BH")
    res <- cbind(feature = rownames(res), res)
    out_file <- paste0("results/tables/limma_", out_prefix, "_", name, ".csv")
    write.csv(res, out_file, row.names = FALSE)
    cat(out_prefix, name, ": FDR<0.05 =", sum(res$adj.P.Val < 0.05, na.rm = TRUE),
        "| FDR<0.10 =", sum(res$adj.P.Val < 0.10, na.rm = TRUE),
        "| p<0.05 =", sum(res$P.Value < 0.05, na.rm = TRUE), "\n")
  }
}

run_limma("data/processed/proteomics_for_limma.csv",
          "data/metadata/groups_proteomics.csv", "proteomics")
run_limma("data/processed/metabolomics_for_limma.csv",
          "data/metadata/groups_metabolomics.csv", "metabolomics")