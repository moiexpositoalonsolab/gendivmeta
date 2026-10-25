# analysis-e3-kakapo.R  (side task E3, 2026-10-25)
# Kakapo (Strigops habroptila) row(s) of the clean pi/He set: two-sided normal tests on (a) the study's reported error under
# ruling R1 (z = Percent.Change / SE.Percent.Change, loci-based SE, tmp/dfpici_locise.csv), (b) the old individuals-based SE
# (SE.Percent.Change.individuals), and (c) Shaw's g (z = HedgesG / sqrt(HedgesG.err), the test behind pvalue_color).
# Bonferroni threshold 0.05 / 916 (all clean pi/He rows, as in the Rmd); Holm and BH adjustments across the same 916 rows.
# Output: tmp/e3_kakapo.csv
setwd("/Users/moisesexpositoalonso/Google Drive/masterprojects/extinction/Response-GenDivMetaAnalysis/gendivmeta")
d <- read.csv("tmp/dfpici_locise.csv"); K <- nrow(d); alpha <- 0.05 / K
tests <- list(
  reported_error_R1 = d$Percent.Change / d$SE.Percent.Change,
  reported_error_old_individualsSE = d$Percent.Change / d$SE.Percent.Change.individuals,
  shaw_g = d$HedgesG / sqrt(d$HedgesG.err))
out <- list(); counts <- list()
for (nm in names(tests)) {
  z <- tests[[nm]]; p <- 2 * pnorm(-abs(z)); holm <- p.adjust(p, "holm"); bh <- p.adjust(p, "BH")
  sig <- !is.na(p) & p < alpha
  counts[[nm]] <- data.frame(test = nm, n_tested = sum(is.finite(z)), bonferroni_sig = sum(sig), declines = sum(sig & z < 0), increases = sum(sig & z > 0))
  for (i in grep("Strigops", d$Binomen.rotl)) {
    out[[length(out) + 1]] <- data.frame(observation = d$observation[i], species = d$Binomen.rotl[i], paper = d$PaperID[i],
      marker = d$Marker.Type[i], N.Loci = d$N.Loci[i], L_ES = d$L.Early[i], n_individuals = paste(d$Early.Sample.N[i], d$Recent.Sample.N[i], sep = "/"),
      Gen.interval = d$Gen.interval[i], Error.Type = d$Error.Type[i], Percent.Change = d$Percent.Change[i],
      SE_used = switch(nm, reported_error_R1 = d$SE.Percent.Change[i], reported_error_old_individualsSE = d$SE.Percent.Change.individuals[i], shaw_g = sqrt(d$HedgesG.err[i])),
      HedgesG = d$HedgesG[i], HedgesG.err = d$HedgesG.err[i], test = nm, z = z[i], P_two_sided = p[i],
      bonferroni_threshold_P = alpha, bonferroni_threshold_z = qnorm(1 - alpha / 2), bonferroni_significant = sig[i],
      P_holm = holm[i], q_BH = bh[i], rank_abs_z = rank(-abs(z), na.last = "keep", ties.method = "min")[i], n_rows = K,
      pvalue_color_in_csv = d$pvalue_color[i])
  }
}
o <- do.call(rbind, out); cc <- do.call(rbind, counts)
write.csv(o, "tmp/e3_kakapo.csv", row.names = FALSE)
write.csv(cc, "tmp/e3_kakapo_test_counts.csv", row.names = FALSE)
print(o[, c("observation", "Percent.Change", "test", "SE_used", "z", "P_two_sided", "bonferroni_significant", "P_holm", "q_BH", "rank_abs_z")], digits = 3)
print(cc)
