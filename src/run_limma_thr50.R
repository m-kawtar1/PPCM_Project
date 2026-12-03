library(limma)
expr <- as.matrix(read.csv("data/processed/proteomics_for_limma_50.csv", row.names = 1, check.names = FALSE))
grp  <- read.csv("data/metadata/groups_proteomics.csv", row.names = 1)
group <- factor(grp[colnames(expr), "Condition"], levels = c("Donor", "DCM", "PPCM"))
design <- model.matrix(~ 0 + group); colnames(design) <- levels(group)
cm <- makeContrasts(PPCM_vs_DCM = PPCM - DCM, PPCM_vs_Donor = PPCM - Donor,
                    DCM_vs_Donor = DCM - Donor, levels = design)
fit2 <- eBayes(contrasts.fit(lmFit(expr, design), cm))

for (name in colnames(cm)) {
  res <- topTable(fit2, coef = name, number = Inf, sort.by = "none")
  res <- cbind(feature = rownames(res), res)
  write.csv(res, paste0("results/tables/limma_proteomics_thr50_", name, ".csv"), row.names = FALSE)
  main  <- read.csv(paste0("results/tables/limma_proteomics_", name, ".csv"))
  s_new <- res$feature[!is.na(res$adj.P.Val) & res$adj.P.Val < 0.05]
  s_old <- main$feature[!is.na(main$adj.P.Val) & main$adj.P.Val < 0.05]
  cat("Filtre 50 %", name, ": à 70 % =", length(s_old), "| à 50 % =", length(s_new),
      "| en commun =", length(intersect(s_old, s_new)), "\n")
}
res <- read.csv("results/tables/limma_proteomics_thr50_PPCM_vs_DCM.csv")
print(res[res$feature %in% c("TNS3", "SBSPON"), c("feature", "logFC", "P.Value", "adj.P.Val")])